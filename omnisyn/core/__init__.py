"""Core high-performance algorithms for OmniSyn (Numba-accelerated)."""

from omnisyn.core.dag_chain import ChainConfig, ChainResult, run_dag_chaining
from omnisyn.core.dup_classify import DUP_CLASSES, DupClassifyResult, classify_duplications
from omnisyn.core.kaks import KaKsResult, compute_kaks_from_aligned_cds, compute_kaks_pairs
from omnisyn.core.tandem import TandemCollapseResult, collapse_tandem_arrays

__all__ = [
    "ChainConfig",
    "ChainResult",
    "DUP_CLASSES",
    "DupClassifyResult",
    "KaKsResult",
    "TandemCollapseResult",
    "classify_duplications",
    "collapse_tandem_arrays",
    "compute_kaks_from_aligned_cds",
    "compute_kaks_pairs",
    "run_dag_chaining",
]
