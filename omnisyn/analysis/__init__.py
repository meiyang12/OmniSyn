"""Evolutionary analysis modules (WGD GMM dating, chromosome ordering, syntenic depth, pan-synteny & fractionation)."""

from omnisyn.analysis.chr_order import PairLayout, TrackLayout, map_interval_to_track, optimize_chromosome_order
from omnisyn.analysis.pan_synteny import (
    FractionationResult,
    PanSyntenyResult,
    build_pan_synteny_matrix,
    compute_fractionation_bias,
    plot_fractionation_bias,
)
from omnisyn.analysis.syntenic_depth import (
    SyntenicDepthResult,
    compute_syntenic_depth,
    filter_blocks_by_quota,
    parse_quota,
)
from omnisyn.analysis.wgd_gmm import WGDModelResult, fit_wgd_gmm, summarize_block_ks

__all__ = [
    "FractionationResult",
    "PairLayout",
    "PanSyntenyResult",
    "SyntenicDepthResult",
    "TrackLayout",
    "WGDModelResult",
    "build_pan_synteny_matrix",
    "compute_fractionation_bias",
    "compute_syntenic_depth",
    "filter_blocks_by_quota",
    "fit_wgd_gmm",
    "map_interval_to_track",
    "optimize_chromosome_order",
    "parse_quota",
    "plot_fractionation_bias",
    "summarize_block_ks",
]
