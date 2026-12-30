"""
贝能达医养康研究院 (Bainengda Medical & Health Research Institute)
测试：tests/test_smoke.py
功能：本地轻量级 Smoke Test（<5 秒），验证 6AW2/6GBG/6GBH 结构解析、
     Type I/II 跨亚型保守热点交集、截短肽提取及环肽多维打分管线。
"""

from pathlib import Path

from src.structure.hopq_interface import (
    analyze_hopq_ceacam1_interface,
    compute_cross_subtype_hotspots,
    extract_interface_truncated_peptides,
)
from src.design.peptide_designer import (
    CyclicPeptideDesigner,
    compute_gravy,
    compute_net_charge,
    evaluate_gastric_acid_stability,
    evaluate_human_7mer_offtarget,
    evaluate_pepsin_cleavage,
)

REPO_ROOT = Path(__file__).resolve().parents[1]
PDB_DIR = REPO_ROOT / "data" / "pdb"


def test_cross_subtype_interface_analysis():
    ana_6aw2 = analyze_hopq_ceacam1_interface(
        PDB_DIR / "6AW2.pdb", hopq_chain="B", ceacam1_chain="A", pdb_id="6AW2", subtype="Type I", resolution=2.68
    )
    ana_6gbg = analyze_hopq_ceacam1_interface(
        PDB_DIR / "6GBG.pdb", hopq_chain="A", ceacam1_chain="D", pdb_id="6GBG", subtype="Type I", resolution=2.80
    )
    ana_6gbh = analyze_hopq_ceacam1_interface(
        PDB_DIR / "6GBH.pdb", hopq_chain="A", ceacam1_chain="B", pdb_id="6GBH", subtype="Type II", resolution=2.59
    )

    assert len(ana_6aw2.ceacam1_contacts) >= 20
    assert len(ana_6gbg.ceacam1_contacts) >= 20
    assert len(ana_6gbh.ceacam1_contacts) >= 20

    summary = compute_cross_subtype_hotspots([ana_6aw2, ana_6gbg, ana_6gbh])
    # Verify core cross-subtype conserved CEACAM1 hotspots
    for core in ("F29", "Q44", "S93", "D94", "L95", "N97"):
        assert core in summary.conserved_ceacam1_residues
    # Q44 and S93 are strictly conserved H-bond anchors across Type I & Type II
    assert "Q44" in summary.conserved_hbond_ceacam1_anchors
    assert "S93" in summary.conserved_hbond_ceacam1_anchors


def test_truncated_peptide_extraction():
    ana_6gbg = analyze_hopq_ceacam1_interface(
        PDB_DIR / "6GBG.pdb", hopq_chain="A", ceacam1_chain="D", pdb_id="6GBG", subtype="Type I", resolution=2.80
    )
    peps = extract_interface_truncated_peptides(
        PDB_DIR / "6GBG.pdb",
        chain="D",
        interface_contacts=ana_6gbg.ceacam1_contacts,
        source_protein="CEACAM1",
    )
    assert len(peps) >= 2
    assert all(8 <= len(p.sequence) <= 16 for p in peps)
    assert peps[0].total_contacts > 20


def test_cyclic_peptide_designer_and_scorers():
    # Acid stability penalizes DP
    s_good, flags_good = evaluate_gastric_acid_stability("CQVIKSDLVNEC", is_cyclic_disulfide=True)
    s_bad, flags_bad = evaluate_gastric_acid_stability("CQVIDPSLVNEC", is_cyclic_disulfide=True)
    assert s_good > s_bad
    assert any("DP" in f for f in flags_bad)

    # Pepsin avoidance rewards Proline flanking Leu/Phe
    p_clean, cuts_clean = evaluate_pepsin_cleavage("CQVPKSDPVNEC")
    p_risky, cuts_risky = evaluate_pepsin_cleavage("CQVLFWYLVNEC")
    assert p_clean > p_risky
    assert len(cuts_risky) > len(cuts_clean)

    # Physical properties & 7-mer off-target
    assert -2.0 < compute_gravy("CQVIKSDLVNEC") < 2.0
    assert compute_net_charge("CQVIKSDLVNEC", ph=2.0) > compute_net_charge("CQVIKSDLVNEC", ph=7.0)
    off_native, hits_native = evaluate_human_7mer_offtarget("CQVIKSDLVNEC")
    off_mut, hits_mut = evaluate_human_7mer_offtarget("CQTIKPDLVNEC")
    assert hits_native > hits_mut
    assert off_mut > off_native

    # Small library generation smoke check
    designer = CyclicPeptideDesigner(seed=42)
    templates = [
        {
            "name": "CEACAM1_FG_Loop_Decoy",
            "design_class": "ceacam1_decoy_cyclic",
            "sequence": "QVIKSDLVNE",
            "anchor_positions": [0, 4, 5, 6, 8],
            "anchor_labels": ["Q89", "S93", "D94", "L95", "N97"],
        }
    ]
    lib = designer.generate_cyclic_library(templates, variants_per_template=15)
    assert len(lib) >= 10
    assert lib[0].composite_score >= lib[-1].composite_score
    assert lib[0].sequence.startswith("C") and lib[0].sequence.endswith("C")
