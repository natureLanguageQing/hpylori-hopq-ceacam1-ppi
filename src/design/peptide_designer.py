"""
贝能达医养康研究院 (Bainengda Medical & Health Research Institute)
模块：src/design/peptide_designer.py
功能：基于 HopQ–CEACAM1 跨亚型保守结合界面（优先 CEACAM1 受体诱饵环肽，辅以 HopQ 结合环拟肽）
     的二硫键环肽生成器与多维成药性打分管线：
     - 跨亚型热点锚点保留率（Hotspot Retention）
     - 胃酸 pH 2.0 化学稳定性（规避 Asp-Pro/Asp-Gly 酸水解、氧化与脱酰胺风险）
     - 胃蛋白酶（Pepsin）酶切位点规避评分
     - 水溶性 Kyte-Doolittle GRAVY 与胃腔(pH 2.0)/黏膜层(pH 7.0)净电荷计算
     - 人源 7-mer 脱靶/自身免疫模拟风险过滤
"""

from __future__ import annotations

import math
import random
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

# Kyte-Doolittle hydropathy index
KYTE_DOOLITTLE: Dict[str, float] = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

# Residue pKa values for Henderson-Hasselbalch charge estimation
PKA_POS: Dict[str, float] = {"K": 10.5, "R": 12.5, "H": 6.0}
PKA_NEG: Dict[str, float] = {"D": 3.9, "E": 4.1, "C": 8.3, "Y": 10.1}
PKA_NTERM = 8.0
PKA_CTERM = 3.1

# Curated human CEACAM family / gastric mucosal Ig-superfamily self-sequence segments
# Used for fast local 7-mer off-target / self-mimicry screening; cloud pipeline expands with UniProt.
DEFAULT_HUMAN_REFERENCE_SEGMENTS: Tuple[str, ...] = (
    # Human CEACAM1 N-domain (P13688, res 35-142, numbering 1-108 in PDB)
    "QLTTESMPFNVAEGKEVLLLVHNLPQQLFGYSWYKGERVDGNRQIVGYAIGTQQATPGPANSGRETIYPNASLLIQNVTQNDTGFYTLQVIKSDLVNEEATGQFHVYP",
    # Human CEACAM5 (CEA) N-domain
    "KLTIESTPFNVAEGKEVLLLVHNLPQHLFGYSWYKGERVDGNRQIIGYVIGTQQATPGPAYSGREIIYPNASLLIQNIIQNDTGFYTLHVIKSDLVNEEATGQFRVYP",
    # Human CEACAM6 N-domain
    "KLTIESTPFNVAEGKEVLLLAHNLPQNRIGYSWYKGERVDGNSLIVGYVIGTQQATPGPAYSGRETIYPNASLLIQNVTQNDTGFYTLQVIKSDLVNEEATGQFHVYP",
    # Human CEACAM3 N-domain
    "KLTIESMPLSVAEGKEVLLLVHNLPQHLFGYSWYKGERVDGNSLIVGYVIGTQQATPGAAYSGRETIYTNASLLIQNVTQNDIGFYTLQVIKSDLVNEEATGQFHVYQ",
    # Gastric mucin MUC5AC / MUC6 conserved motif fragments
    "TTSTTSAPTTSTTSGPGTTPSPVPTTSTTSAPTTSTTSAP",
)

# Gastric-stable, pepsin-resistant hydrophilic & turn-compatible substitution pool
GASTRIC_FRIENDLY_AA: Tuple[str, ...] = ("T", "S", "Q", "N", "P", "G", "K", "R", "A", "V", "E", "H")


def build_7mer_index(sequences: Iterable[str]) -> Set[str]:
    """构建人源参考蛋白 7-mer 精确匹配哈希索引。"""
    index: Set[str] = set()
    for seq in sequences:
        s = seq.strip().upper()
        for i in range(max(0, len(s) - 6)):
            index.add(s[i : i + 7])
    return index


def compute_gravy(sequence: str) -> float:
    """计算 Kyte-Doolittle 亲疏水指数 GRAVY（负值越亲水，理想水溶性范围 [-1.5, +0.4]）。"""
    seq = sequence.strip().upper()
    if not seq:
        return 0.0
    vals = [KYTE_DOOLITTLE.get(aa, 0.0) for aa in seq]
    return round(sum(vals) / len(vals), 3)


def compute_net_charge(sequence: str, ph: float = 7.0, is_cyclic_disulfide: bool = True) -> float:
    """基于 Henderson-Hasselbalch 方程计算给定 pH 下的多肽净电荷。"""
    seq = sequence.strip().upper()
    if not seq:
        return 0.0
    charge = 0.0
    # N-terminus (+1) and C-terminus (-1)
    charge += 1.0 / (1.0 + 10.0 ** (ph - PKA_NTERM))
    charge -= 1.0 / (1.0 + 10.0 ** (PKA_CTERM - ph))

    for aa in seq:
        if aa in PKA_POS:
            charge += 1.0 / (1.0 + 10.0 ** (ph - PKA_POS[aa]))
        elif aa in PKA_NEG:
            # Disulfide-bonded Cys thiols are oxidized and do not ionize
            if aa == "C" and is_cyclic_disulfide:
                continue
            charge -= 1.0 / (1.0 + 10.0 ** (PKA_NEG[aa] - ph))
    return round(charge, 2)


def evaluate_pepsin_cleavage(sequence: str) -> Tuple[float, List[int]]:
    """
    评估胃蛋白酶（Pepsin, pH 1.5–3.0 活性）酶切位点规避得分。
    Pepsin 偏好切割 P1 或 P1' 为 F/L/W/Y 的肽键；若 P2/P1'/P2' 为 P，或 P3 为 K/R/H，则切割显著受抑制。
    返回: (avoidance_score in [0, 1], susceptible_cut_indices)
    """
    seq = sequence.strip().upper()
    n = len(seq)
    if n < 2:
        return 1.0, []

    primary_cleave = {"F", "L", "W", "Y"}
    cut_sites: List[int] = []
    for i in range(n - 1):
        p1 = seq[i]
        p1_prime = seq[i + 1]
        if p1 in primary_cleave or p1_prime in primary_cleave:
            # Check pepsin blocking rules
            p2 = seq[i - 1] if i - 1 >= 0 else ""
            p2_prime = seq[i + 2] if i + 2 < n else ""
            p3 = seq[i - 2] if i - 2 >= 0 else ""
            if "P" in (p2, p1_prime, p2_prime) or p3 in ("K", "R", "H"):
                continue
            # Both P1 and P1' aromatic/Leu is high-risk; single aromatic/Leu is moderate-risk
            if p1 in primary_cleave and p1_prime in primary_cleave:
                cut_sites.append(i)
                cut_sites.append(i)  # double weight for tandem aromatic/Leu
            else:
                cut_sites.append(i)

    # Exponential decay with effective cut site count
    score = math.exp(-0.35 * len(cut_sites))
    return round(score, 4), sorted(set(cut_sites))


def evaluate_gastric_acid_stability(sequence: str, is_cyclic_disulfide: bool = True) -> Tuple[float, List[str]]:
    """
    评估胃酸 pH 2.0 环境下的化学稳定性：
    - 严厉惩罚 DP (Asp-Pro) 强酸水解位点
    - 惩罚 DG / DS 异构化/水解位点
    - 惩罚 NG / NS 脱酰胺位点与 M / W 氧化位点
    - 奖励二硫键环化（C...C）构象刚性与抗蛋白酶降解能力
    """
    seq = sequence.strip().upper()
    flags: List[str] = []
    penalty = 0.0

    for motif, pen, label in [
        ("DP", 0.35, "acid_labile_DP"),
        ("DG", 0.15, "acid_isomer_DG"),
        ("DS", 0.10, "acid_isomer_DS"),
        ("NG", 0.12, "deamidation_NG"),
        ("NS", 0.08, "deamidation_NS"),
    ]:
        cnt = seq.count(motif)
        if cnt > 0:
            penalty += cnt * pen
            flags.append(f"{label}x{cnt}")

    ox_count = seq.count("M") + seq.count("W")
    if ox_count > 0:
        penalty += 0.08 * ox_count
        flags.append(f"oxidation_MWx{ox_count}")

    base = 0.88 + (0.12 if is_cyclic_disulfide and seq.count("C") == 2 else 0.0)
    score = max(0.05, min(1.0, base - penalty))
    return round(score, 4), flags


def evaluate_human_7mer_offtarget(
    sequence: str,
    human_7mer_index: Optional[Set[str]] = None,
) -> Tuple[float, int]:
    """
    检查候选多肽的所有 7-mer 滑窗与人源参考蛋白库（含 CEACAM 家族与胃黏膜蛋白）的重叠度。
    对于受体诱饵肽，完全 7-mer 连续一致可能引发抗自身 CEACAM1 免疫交叉反应，
    因此适度引入非锚点突变以打破连续 7-mer 自身表位同时保留关键结合热点！
    返回: (safety_score in [0, 1], exact_7mer_hits)
    """
    seq = sequence.strip().upper()
    if len(seq) < 7:
        return 1.0, 0
    idx = human_7mer_index if human_7mer_index is not None else build_7mer_index(DEFAULT_HUMAN_REFERENCE_SEGMENTS)
    total_windows = len(seq) - 6
    hits = sum(1 for i in range(total_windows) if seq[i : i + 7] in idx)
    # 0 hits -> 1.0; hits penalized smoothly
    safety = max(0.1, 1.0 - (hits / max(1, total_windows)) * 0.85)
    return round(safety, 4), hits


def evaluate_solubility_charge(gravy: float, charge_ph2: float, charge_ph7: float) -> float:
    """综合评价水溶性（理想 GRAVY -1.2 ~ +0.2）与胃腔/黏膜层电荷分布。"""
    # Optimal GRAVY around -0.5
    gravy_score = math.exp(-((gravy + 0.5) ** 2) / (2.0 * 0.9 ** 2))
    # Prefer mild positive charge at pH 7 (+0.5 to +3.0) for mucus compatibility & solubility
    charge_score = math.exp(-((charge_ph7 - 1.5) ** 2) / (2.0 * 2.5 ** 2))
    # Avoid extreme hyper-cationic aggregation at pH 2 (> +6)
    ph2_penalty = 0.85 if charge_ph2 > 6.0 else 1.0
    return round(min(1.0, (0.65 * gravy_score + 0.35 * charge_score) * ph2_penalty), 4)


@dataclass
class PeptideCandidate:
    candidate_id: str
    template_name: str
    design_class: str  # "ceacam1_decoy_cyclic" or "hopq_loop_cyclic"
    sequence: str
    is_cyclic_disulfide: bool
    length: int
    preserved_anchors: List[str]
    hotspot_retention_score: float
    gastric_acid_score: float
    pepsin_avoidance_score: float
    solubility_charge_score: float
    offtarget_safety_score: float
    composite_score: float
    gravy: float
    net_charge_ph2: float
    net_charge_ph7: float
    pepsin_cut_sites: List[int] = field(default_factory=list)
    acid_liability_flags: List[str] = field(default_factory=list)
    human_7mer_hits: int = 0


class CyclicPeptideDesigner:
    """
    基于 HopQ–CEACAM1 跨亚型保守界面的二硫键环肽设计器。
    策略：
    1. 优先以 CEACAM1 跨亚型保守表位（FG-loop: Q89-N97; CC'-loop: V39-T56; C-strand: F29-Y34）
       作为受体诱饵骨架（直接结合 HopQ Type I/II，不干扰宿主内源 CEACAM1 信号），
       并可辅以 HopQ CL1/CL2 保守结合环拟肽作为机制对照。
    2. 在两端引入半胱氨酸二硫键夹（C-...-C）或利用天然 Cys 锁环，提升构象刚性与抗胃蛋白酶能力。
    3. 锁定关键跨亚型热点锚点（如 FG-loop 的 S93/D94/L95/N97、CC'-loop 的 Q44/G41/T52、C-strand 的 F29/Y34），
       在非锚点位点进行胃酸稳定性、抗胃蛋白酶（引入 P/K/R 阻断切割）及打破人源 7-mer 连续表位的定向演化。
    """

    def __init__(
        self,
        weights: Optional[Dict[str, float]] = None,
        human_7mer_index: Optional[Set[str]] = None,
        seed: int = 42,
    ) -> None:
        self.weights = weights or {
            "hotspot_retention": 0.30,
            "gastric_acid_stability": 0.20,
            "pepsin_avoidance": 0.20,
            "solubility_charge": 0.15,
            "offtarget_safety": 0.15,
        }
        self.human_7mer_index = (
            human_7mer_index
            if human_7mer_index is not None
            else build_7mer_index(DEFAULT_HUMAN_REFERENCE_SEGMENTS)
        )
        self.rng = random.Random(seed)

    def score_peptide(
        self,
        candidate_id: str,
        template_name: str,
        design_class: str,
        sequence: str,
        anchor_indices: Sequence[int],
        anchor_labels: Sequence[str],
        native_anchor_aas: Sequence[str],
        is_cyclic_disulfide: bool = True,
    ) -> PeptideCandidate:
        seq = sequence.strip().upper()
        # Hotspot retention
        preserved: List[str] = []
        for idx, lbl, nat_aa in zip(anchor_indices, anchor_labels, native_anchor_aas):
            if 0 <= idx < len(seq) and seq[idx] == nat_aa:
                preserved.append(lbl)
        hotspot_score = round(len(preserved) / max(1, len(anchor_indices)), 4)

        acid_score, acid_flags = evaluate_gastric_acid_stability(seq, is_cyclic_disulfide)
        pepsin_score, cut_sites = evaluate_pepsin_cleavage(seq)
        gravy = compute_gravy(seq)
        q_ph2 = compute_net_charge(seq, ph=2.0, is_cyclic_disulfide=is_cyclic_disulfide)
        q_ph7 = compute_net_charge(seq, ph=7.0, is_cyclic_disulfide=is_cyclic_disulfide)
        sol_score = evaluate_solubility_charge(gravy, q_ph2, q_ph7)
        off_score, hits_7mer = evaluate_human_7mer_offtarget(seq, self.human_7mer_index)

        comp = (
            self.weights["hotspot_retention"] * hotspot_score
            + self.weights["gastric_acid_stability"] * acid_score
            + self.weights["pepsin_avoidance"] * pepsin_score
            + self.weights["solubility_charge"] * sol_score
            + self.weights["offtarget_safety"] * off_score
        )

        return PeptideCandidate(
            candidate_id=candidate_id,
            template_name=template_name,
            design_class=design_class,
            sequence=seq,
            is_cyclic_disulfide=is_cyclic_disulfide,
            length=len(seq),
            preserved_anchors=preserved,
            hotspot_retention_score=hotspot_score,
            gastric_acid_score=acid_score,
            pepsin_avoidance_score=pepsin_score,
            solubility_charge_score=sol_score,
            offtarget_safety_score=off_score,
            composite_score=round(comp, 4),
            gravy=gravy,
            net_charge_ph2=q_ph2,
            net_charge_ph7=q_ph7,
            pepsin_cut_sites=cut_sites,
            acid_liability_flags=acid_flags,
            human_7mer_hits=hits_7mer,
        )

    def generate_cyclic_library(
        self,
        templates: Sequence[Dict[str, object]],
        variants_per_template: int = 40,
        disulfide_flank: bool = True,
    ) -> List[PeptideCandidate]:
        """
        基于界面提取的模板生成二硫键环肽优化文库并按综合成药性得分排序。
        每个模板字典包含: name, design_class, sequence, anchor_positions (0-based), anchor_labels.
        """
        seen: Set[str] = set()
        candidates: List[PeptideCandidate] = []
        counter = 1

        for tpl in templates:
            name = str(tpl["name"])
            dclass = str(tpl.get("design_class", "ceacam1_decoy_cyclic"))
            raw_seq = str(tpl["sequence"]).strip().upper()
            raw_anchors = list(tpl.get("anchor_positions", []))
            anchor_labels = list(tpl.get("anchor_labels", [f"P{i}" for i in raw_anchors]))

            if disulfide_flank and not (raw_seq.startswith("C") and raw_seq.endswith("C")):
                base_seq = f"C{raw_seq}C"
                anchor_indices = [i + 1 for i in raw_anchors]
            else:
                base_seq = raw_seq
                anchor_indices = list(raw_anchors)

            native_anchor_aas = [base_seq[i] for i in anchor_indices if 0 <= i < len(base_seq)]
            locked = set(anchor_indices) | {0, len(base_seq) - 1}
            mutable_positions = [i for i in range(len(base_seq)) if i not in locked]

            # 1. Include native cyclized template
            if base_seq not in seen:
                seen.add(base_seq)
                candidates.append(
                    self.score_peptide(
                        candidate_id=f"BND-HQ-{counter:03d}",
                        template_name=name,
                        design_class=dclass,
                        sequence=base_seq,
                        anchor_indices=anchor_indices,
                        anchor_labels=anchor_labels,
                        native_anchor_aas=native_anchor_aas,
                        is_cyclic_disulfide=True,
                    )
                )
                counter += 1

            # 2. Generate rational gastric-hardened & off-target-broken variants
            for _ in range(variants_per_template):
                chars = list(base_seq)
                if mutable_positions:
                    n_mut = self.rng.randint(1, min(4, len(mutable_positions)))
                    chosen = self.rng.sample(mutable_positions, k=n_mut)
                    for pos in chosen:
                        # Prefer P/K/R adjacent to aromatic/Leu anchors to block pepsin,
                        # while avoiding creating DP acid-labile bonds
                        prev_aa = chars[pos - 1] if pos > 0 else ""
                        next_aa = chars[pos + 1] if pos + 1 < len(chars) else ""
                        pool = list(GASTRIC_FRIENDLY_AA)
                        if prev_aa == "D":
                            pool = [aa for aa in pool if aa not in ("P", "G", "S")]
                        if next_aa in ("F", "L", "W", "Y") and prev_aa != "D":
                            pool = ["P", "K", "R", "T", "Q", "S"]
                        chars[pos] = self.rng.choice(pool)

                mut_seq = "".join(chars)
                if mut_seq in seen:
                    continue
                seen.add(mut_seq)
                candidates.append(
                    self.score_peptide(
                        candidate_id=f"BND-HQ-{counter:03d}",
                        template_name=name,
                        design_class=dclass,
                        sequence=mut_seq,
                        anchor_indices=anchor_indices,
                        anchor_labels=anchor_labels,
                        native_anchor_aas=native_anchor_aas,
                        is_cyclic_disulfide=True,
                    )
                )
                counter += 1

        candidates.sort(key=lambda c: (-c.composite_score, -c.hotspot_retention_score))
        return candidates
