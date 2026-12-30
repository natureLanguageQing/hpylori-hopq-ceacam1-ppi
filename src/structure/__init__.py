"""贝能达医养康研究院 | 结构解析子模块 (HopQ–CEACAM1 Interface Analysis)."""
from .hopq_interface import (
    InterfaceAnalysis,
    CrossSubtypeHotspotSummary,
    TruncatedInterfacePeptide,
    analyze_hopq_ceacam1_interface,
    compute_cross_subtype_hotspots,
    extract_interface_truncated_peptides,
)

__all__ = [
    "InterfaceAnalysis",
    "CrossSubtypeHotspotSummary",
    "TruncatedInterfacePeptide",
    "analyze_hopq_ceacam1_interface",
    "compute_cross_subtype_hotspots",
    "extract_interface_truncated_peptides",
]
