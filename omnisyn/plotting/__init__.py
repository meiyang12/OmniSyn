"""Publication-grade vector visualization and offline HTML report modules."""

from omnisyn.plotting.circos_plot import plot_circos_wgd
from omnisyn.plotting.depth_plot import plot_syntenic_depth
from omnisyn.plotting.dual_mode_gain import plot_dual_mode_gain
from omnisyn.plotting.dup_ks_panel import plot_dup_ks_panel
from omnisyn.plotting.html_report import build_html_report
from omnisyn.plotting.ks_dotplot import plot_ks_dotplot
from omnisyn.plotting.macro_ribbon import plot_macro_ribbon
from omnisyn.plotting.micro_locus import parse_highlight_groups, plot_micro_locus
from omnisyn.plotting.multi_macro import optimize_multi_species_layouts, plot_multi_macro_ribbon
from omnisyn.plotting.multi_micro import (
    parse_genomic_region,
    plot_multi_micro_locus,
    select_window_around_genes,
)

__all__ = [
    "build_html_report",
    "optimize_multi_species_layouts",
    "parse_genomic_region",
    "parse_highlight_groups",
    "plot_circos_wgd",
    "plot_dual_mode_gain",
    "plot_dup_ks_panel",
    "plot_ks_dotplot",
    "plot_macro_ribbon",
    "plot_micro_locus",
    "plot_multi_macro_ribbon",
    "plot_multi_micro_locus",
    "plot_syntenic_depth",
    "select_window_around_genes",
]
