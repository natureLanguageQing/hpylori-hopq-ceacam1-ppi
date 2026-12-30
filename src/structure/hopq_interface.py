"""
贝能达医养康研究院 (Bainengda Medical & Health Research Institute)
模块：src/structure/hopq_interface.py
功能：精确解析 RCSB PDB 6AW2 / 6GBG (Type I) 与 6GBH (Type II) 的 HopQ–CEACAM1 结合界面，
     计算重原子接触残基（≤4.5 Å）、极性氢键（≤3.5 Å）、疏水锚点（≤4.2 Å）、
     跨亚型 Type I / Type II 共有保守热点交集，并支持高密度界面截短肽自动提取。
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

AA3_TO_1: Dict[str, str] = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}

HYDROPHOBIC_RESIDUES = {"A", "V", "I", "L", "M", "F", "W", "Y", "P"}


@dataclass
class AtomRecord:
    chain: str
    resseq: int
    resname: str
    aa1: str
    atom_name: str
    element: str
    coord: Tuple[float, float, float]

    @property
    def res_label(self) -> str:
        return f"{self.aa1}{self.resseq}"


@dataclass
class ResidueContact:
    res_label: str
    resseq: int
    aa1: str
    contact_count: int
    min_distance: float
    partner_residues: List[str] = field(default_factory=list)


@dataclass
class HBondInteraction:
    hopq_res: str
    hopq_atom: str
    ceacam1_res: str
    ceacam1_atom: str
    distance: float


@dataclass
class HydrophobicAnchor:
    hopq_res: str
    ceacam1_res: str
    min_distance: float
    atom_pairs: int


@dataclass
class InterfaceAnalysis:
    pdb_id: str
    subtype: str
    resolution: float
    hopq_chain: str
    ceacam1_chain: str
    hopq_length: int
    ceacam1_length: int
    hopq_contacts: Dict[str, ResidueContact]
    ceacam1_contacts: Dict[str, ResidueContact]
    hbonds: List[HBondInteraction]
    hydrophobic_anchors: List[HydrophobicAnchor]
    total_heavy_atom_contacts: int

    def top_ceacam1_hotspots(self, top_n: int = 12) -> List[ResidueContact]:
        return sorted(
            self.ceacam1_contacts.values(),
            key=lambda r: (-r.contact_count, r.min_distance),
        )[:top_n]

    def top_hopq_hotspots(self, top_n: int = 12) -> List[ResidueContact]:
        return sorted(
            self.hopq_contacts.values(),
            key=lambda r: (-r.contact_count, r.min_distance),
        )[:top_n]


@dataclass
class CrossSubtypeHotspotSummary:
    pdb_ids: List[str]
    conserved_ceacam1_residues: List[str]
    ranked_ceacam1_hotspots: List[Dict[str, object]]
    conserved_hbond_ceacam1_anchors: List[str]
    conserved_hydrophobic_ceacam1_anchors: List[str]
    hopq_homologous_motifs: Dict[str, Dict[str, str]]


@dataclass
class TruncatedInterfacePeptide:
    source_pdb: str
    source_chain: str
    source_protein: str
    region_name: str
    start_resseq: int
    end_resseq: int
    sequence: str
    hotspot_positions: List[str]
    total_contacts: int
    contact_density: float


def parse_pdb_atoms(pdb_path: str | Path) -> Tuple[Dict[str, List[AtomRecord]], Dict[str, Dict[int, str]]]:
    """解析 PDB ATOM 记录（仅保留重原子与主构象 altLoc ' '/ 'A'）。"""
    chains: Dict[str, List[AtomRecord]] = defaultdict(list)
    chain_seqs: Dict[str, Dict[int, str]] = defaultdict(dict)

    with open(pdb_path, "r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if not line.startswith("ATOM  "):
                continue
            alt_loc = line[16]
            if alt_loc not in (" ", "A"):
                continue
            resname = line[17:20].strip()
            aa1 = AA3_TO_1.get(resname)
            if aa1 is None:
                continue
            atom_name = line[12:16].strip()
            element = line[76:78].strip() or atom_name[0]
            if element.upper() == "H":
                continue
            chain = line[21].strip()
            resseq = int(line[22:26].strip())
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])

            chains[chain].append(
                AtomRecord(
                    chain=chain,
                    resseq=resseq,
                    resname=resname,
                    aa1=aa1,
                    atom_name=atom_name,
                    element=element.upper(),
                    coord=(x, y, z),
                )
            )
            chain_seqs[chain][resseq] = aa1

    return dict(chains), dict(chain_seqs)


def analyze_hopq_ceacam1_interface(
    pdb_path: str | Path,
    hopq_chain: str,
    ceacam1_chain: str,
    pdb_id: str = "",
    subtype: str = "Type I",
    resolution: float = 0.0,
    heavy_atom_cutoff: float = 4.5,
    hbond_cutoff: float = 3.5,
    hydrophobic_cutoff: float = 4.2,
) -> InterfaceAnalysis:
    """使用向量化欧氏距离矩阵计算 HopQ–CEACAM1 结合界面几何特征。"""
    pdb_path = Path(pdb_path)
    if not pdb_id:
        pdb_id = pdb_path.stem.upper()

    chains, chain_seqs = parse_pdb_atoms(pdb_path)
    if hopq_chain not in chains:
        raise ValueError(f"{pdb_id}: HopQ chain '{hopq_chain}' not found (available: {list(chains)})")
    if ceacam1_chain not in chains:
        raise ValueError(f"{pdb_id}: CEACAM1 chain '{ceacam1_chain}' not found (available: {list(chains)})")

    hq_atoms = chains[hopq_chain]
    ce_atoms = chains[ceacam1_chain]

    hq_coords = np.array([a.coord for a in hq_atoms], dtype=np.float64)
    ce_coords = np.array([a.coord for a in ce_atoms], dtype=np.float64)

    # Vectorized pairwise squared distances
    diff = hq_coords[:, None, :] - ce_coords[None, :, :]
    dist_sq = np.einsum("ijk,ijk->ij", diff, diff)
    hq_idx, ce_idx = np.where(dist_sq <= heavy_atom_cutoff * heavy_atom_cutoff)
    dists = np.sqrt(dist_sq[hq_idx, ce_idx])

    hq_counts: Dict[str, int] = defaultdict(int)
    hq_min_d: Dict[str, float] = {}
    hq_meta: Dict[str, Tuple[int, str]] = {}
    hq_partners: Dict[str, set[str]] = defaultdict(set)

    ce_counts: Dict[str, int] = defaultdict(int)
    ce_min_d: Dict[str, float] = {}
    ce_meta: Dict[str, Tuple[int, str]] = {}
    ce_partners: Dict[str, set[str]] = defaultdict(set)

    hbond_best: Dict[Tuple[str, str], HBondInteraction] = {}
    hydro_pairs: Dict[Tuple[str, str], Tuple[float, int]] = {}

    for i, j, d in zip(hq_idx.tolist(), ce_idx.tolist(), dists.tolist()):
        a_hq = hq_atoms[i]
        a_ce = ce_atoms[j]
        lbl_hq = a_hq.res_label
        lbl_ce = a_ce.res_label

        hq_counts[lbl_hq] += 1
        hq_meta[lbl_hq] = (a_hq.resseq, a_hq.aa1)
        hq_partners[lbl_hq].add(lbl_ce)
        if lbl_hq not in hq_min_d or d < hq_min_d[lbl_hq]:
            hq_min_d[lbl_hq] = d

        ce_counts[lbl_ce] += 1
        ce_meta[lbl_ce] = (a_ce.resseq, a_ce.aa1)
        ce_partners[lbl_ce].add(lbl_hq)
        if lbl_ce not in ce_min_d or d < ce_min_d[lbl_ce]:
            ce_min_d[lbl_ce] = d

        # Polar H-bond candidate (N/O <= 3.5 A)
        if d <= hbond_cutoff and a_hq.element in ("N", "O") and a_ce.element in ("N", "O"):
            key = (lbl_hq, lbl_ce)
            if key not in hbond_best or d < hbond_best[key].distance:
                hbond_best[key] = HBondInteraction(
                    hopq_res=lbl_hq,
                    hopq_atom=a_hq.atom_name,
                    ceacam1_res=lbl_ce,
                    ceacam1_atom=a_ce.atom_name,
                    distance=round(d, 3),
                )

        # Hydrophobic anchor candidate (C/S <= 4.2 A between nonpolar residues)
        if (
            d <= hydrophobic_cutoff
            and a_hq.element in ("C", "S")
            and a_ce.element in ("C", "S")
            and a_hq.aa1 in HYDROPHOBIC_RESIDUES
            and a_ce.aa1 in HYDROPHOBIC_RESIDUES
        ):
            key = (lbl_hq, lbl_ce)
            if key not in hydro_pairs:
                hydro_pairs[key] = (d, 1)
            else:
                prev_d, prev_c = hydro_pairs[key]
                hydro_pairs[key] = (min(prev_d, d), prev_c + 1)

    hopq_contacts = {
        lbl: ResidueContact(
            res_label=lbl,
            resseq=hq_meta[lbl][0],
            aa1=hq_meta[lbl][1],
            contact_count=cnt,
            min_distance=round(hq_min_d[lbl], 3),
            partner_residues=sorted(hq_partners[lbl], key=lambda x: int(x[1:])),
        )
        for lbl, cnt in hq_counts.items()
    }
    ceacam1_contacts = {
        lbl: ResidueContact(
            res_label=lbl,
            resseq=ce_meta[lbl][0],
            aa1=ce_meta[lbl][1],
            contact_count=cnt,
            min_distance=round(ce_min_d[lbl], 3),
            partner_residues=sorted(ce_partners[lbl], key=lambda x: int(x[1:])),
        )
        for lbl, cnt in ce_counts.items()
    }

    hbonds = sorted(hbond_best.values(), key=lambda h: h.distance)
    hydro_anchors = sorted(
        [
            HydrophobicAnchor(
                hopq_res=k[0],
                ceacam1_res=k[1],
                min_distance=round(v[0], 3),
                atom_pairs=v[1],
            )
            for k, v in hydro_pairs.items()
        ],
        key=lambda x: (-x.atom_pairs, x.min_distance),
    )

    return InterfaceAnalysis(
        pdb_id=pdb_id,
        subtype=subtype,
        resolution=resolution,
        hopq_chain=hopq_chain,
        ceacam1_chain=ceacam1_chain,
        hopq_length=len(chain_seqs[hopq_chain]),
        ceacam1_length=len(chain_seqs[ceacam1_chain]),
        hopq_contacts=hopq_contacts,
        ceacam1_contacts=ceacam1_contacts,
        hbonds=hbonds,
        hydrophobic_anchors=hydro_anchors,
        total_heavy_atom_contacts=int(len(dists)),
    )


def compute_cross_subtype_hotspots(
    analyses: Sequence[InterfaceAnalysis],
) -> CrossSubtypeHotspotSummary:
    """计算 Type I (6AW2/6GBG) 与 Type II (6GBH) 跨亚型共有保守热点交集与核心锚点。"""
    if not analyses:
        raise ValueError("At least one InterfaceAnalysis is required.")

    ce_sets = [set(a.ceacam1_contacts.keys()) for a in analyses]
    conserved_ce = sorted(set.intersection(*ce_sets), key=lambda x: int(x[1:]))

    ranked: List[Dict[str, object]] = []
    for res in conserved_ce:
        per_pdb = {a.pdb_id: a.ceacam1_contacts[res].contact_count for a in analyses}
        total_c = sum(per_pdb.values())
        min_d = min(a.ceacam1_contacts[res].min_distance for a in analyses)
        hbond_pdbs = [
            a.pdb_id for a in analyses if any(h.ceacam1_res == res for h in a.hbonds)
        ]
        hydro_pdbs = [
            a.pdb_id for a in analyses if any(hy.ceacam1_res == res for hy in a.hydrophobic_anchors)
        ]
        ranked.append(
            {
                "residue": res,
                "resseq": int(res[1:]),
                "total_contacts": total_c,
                "mean_contacts": round(total_c / len(analyses), 2),
                "min_distance": round(min_d, 3),
                "per_pdb_contacts": per_pdb,
                "hbond_in_pdbs": hbond_pdbs,
                "hydrophobic_in_pdbs": hydro_pdbs,
            }
        )
    ranked.sort(key=lambda r: (-int(r["total_contacts"]), float(r["min_distance"])))

    conserved_hb = [
        str(r["residue"]) for r in ranked if len(r["hbond_in_pdbs"]) == len(analyses)
    ]
    conserved_hy = [
        str(r["residue"]) for r in ranked if len(r["hydrophobic_in_pdbs"]) == len(analyses)
    ]

    # Structural homology mapping between Type I (6AW2/6GBG) and Type II (6GBH) HopQ binding loops
    hopq_homologous_motifs = {
        "CL1_CysClasp_N": {
            "Type_I_6AW2_6GBG": "I102-C103-G104-G105-Y106-T107-K108-S109-P110-G111",
            "Type_II_6GBH": "I106-C107-G108-G109-Y110-T111-D112-K113-P114-N115",
            "role": "Disulfide-clamped β-hairpin hydrophobic wall & T56/N42/F29 contact anchor",
        },
        "CL1_CysClasp_C": {
            "Type_I_6AW2_6GBG": "C132-G133-G134-S135-T136-N137-S138 ... T149-L150",
            "Type_II_6GBH": "C136-G137-G138(H138)-V139-G140-L141-L142 ... N147-N148",
            "role": "Core H-bond β-zipper with CEACAM1 FG-loop (N97/L95) & CC'-loop (Q44)",
        },
        "CL2_BackboneAnchor": {
            "Type_I_6AW2_6GBG": "C238-P239-I240(M240)-L241-I242-A243",
            "Type_II_6GBH": "C238-P239-Q240-L241-K242-G243 (+ extended G262-A263-N264)",
            "role": "Conserved backbone NH (A243/G243) H-bond to CEACAM1 S93 carbonyl O",
        },
    }

    return CrossSubtypeHotspotSummary(
        pdb_ids=[a.pdb_id for a in analyses],
        conserved_ceacam1_residues=conserved_ce,
        ranked_ceacam1_hotspots=ranked,
        conserved_hbond_ceacam1_anchors=conserved_hb,
        conserved_hydrophobic_ceacam1_anchors=conserved_hy,
        hopq_homologous_motifs=hopq_homologous_motifs,
    )


def extract_interface_truncated_peptides(
    pdb_path: str | Path,
    chain: str,
    interface_contacts: Dict[str, ResidueContact],
    source_protein: str = "CEACAM1",
    min_len: int = 8,
    max_len: int = 16,
    max_gap: int = 4,
) -> List[TruncatedInterfacePeptide]:
    """从结合界面连续高接触区域自动提取截短多肽模板（供后续环化与亲和力/胃酸稳定性优化）。"""
    pdb_path = Path(pdb_path)
    _, chain_seqs = parse_pdb_atoms(pdb_path)
    seq_map = chain_seqs.get(chain, {})
    if not seq_map or not interface_contacts:
        return []

    sorted_hot = sorted(interface_contacts.values(), key=lambda r: r.resseq)

    # Cluster interface residues separated by <= max_gap residues
    clusters: List[List[ResidueContact]] = []
    cur: List[ResidueContact] = [sorted_hot[0]]
    for rc in sorted_hot[1:]:
        if rc.resseq - cur[-1].resseq <= max_gap:
            cur.append(rc)
        else:
            clusters.append(cur)
            cur = [rc]
    clusters.append(cur)

    all_resseqs = sorted(seq_map.keys())
    min_seq, max_seq = all_resseqs[0], all_resseqs[-1]

    peptides: List[TruncatedInterfacePeptide] = []
    for idx, cl in enumerate(clusters, start=1):
        start = cl[0].resseq
        end = cl[-1].resseq
        # Expand symmetrically if shorter than min_len
        while (end - start + 1) < min_len:
            if start > min_seq:
                start -= 1
            if (end - start + 1) < min_len and end < max_seq:
                end += 1
            if start == min_seq and end == max_seq:
                break

        # If longer than max_len, pick the highest-contact contiguous window of length max_len
        if (end - start + 1) > max_len:
            best_score = -1
            best_win = (start, start + max_len - 1)
            for w_start in range(start, end - max_len + 2):
                w_end = w_start + max_len - 1
                score = sum(r.contact_count for r in cl if w_start <= r.resseq <= w_end)
                if score > best_score:
                    best_score = score
                    best_win = (w_start, w_end)
            start, end = best_win

        seq_chars = [seq_map[pos] for pos in range(start, end + 1) if pos in seq_map]
        seq = "".join(seq_chars)
        if len(seq) < min_len:
            continue

        hot_in_win = [r for r in cl if start <= r.resseq <= end]
        tot_contacts = sum(r.contact_count for r in hot_in_win)
        density = round(tot_contacts / len(seq), 2)

        # Assign human-readable structural region names for CEACAM1 / HopQ
        if source_protein.upper() == "CEACAM1":
            if start <= 35:
                region = "CEACAM1_C_strand_F29_Y34"
            elif start <= 60:
                region = "CEACAM1_CCprime_loop_V39_T56"
            elif start >= 85:
                region = "CEACAM1_FG_loop_Q89_N97"
            else:
                region = f"CEACAM1_region_{idx}"
        else:
            region = f"{source_protein}_loop_{start}_{end}"

        peptides.append(
            TruncatedInterfacePeptide(
                source_pdb=pdb_path.stem.upper(),
                source_chain=chain,
                source_protein=source_protein,
                region_name=region,
                start_resseq=start,
                end_resseq=end,
                sequence=seq,
                hotspot_positions=[r.res_label for r in hot_in_win],
                total_contacts=tot_contacts,
                contact_density=density,
            )
        )

    peptides.sort(key=lambda p: (-p.total_contacts, -p.contact_density))
    return peptides
