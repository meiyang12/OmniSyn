"""Shared publication-grade Matplotlib styling, journal themes, and custom color overrides."""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Optional, Sequence

import matplotlib
import yaml

matplotlib.use("Agg")
import matplotlib.pyplot as plt


# Built-in curated publication themes
THEMES: Dict[str, Dict[str, object]] = {
    "default": {
        "palette": {
            "collinear": "#2A9D8F",
            "inverted": "#E76F51",
            "seq": "#264653",
            "3di": "#E9C46A",
            "3di_accent": "#D95F02",
            "highlight": "#C1121F",
            "chr_a": "#3A5A78",
            "chr_b": "#5C7A67",
            "gene_plus": "#457B9D",
            "gene_minus": "#8D99AE",
            "wgd": "#1D3557",
            "tandem": "#E63946",
            "proximal": "#F4A261",
            "transposed": "#2A9D8F",
            "dispersed": "#8E9AAF",
            "singleton": "#CED4DA",
        },
        "chrom_colors": [
            "#2A9D8F", "#E76F51", "#3A86FF", "#F4A261", "#8338EC",
            "#06D6A0", "#EF476F", "#118AB2", "#D4A373", "#588157",
        ],
        "ks_cmap": "viridis_r",
    },
    "nature": {
        "palette": {
            "collinear": "#00A087",
            "inverted": "#E64B35",
            "seq": "#3C5488",
            "3di": "#F39B7F",
            "3di_accent": "#E64B35",
            "highlight": "#DC0000",
            "chr_a": "#3C5488",
            "chr_b": "#00A087",
            "gene_plus": "#4DBBD5",
            "gene_minus": "#8491B4",
            "wgd": "#3C5488",
            "tandem": "#E64B35",
            "proximal": "#F39B7F",
            "transposed": "#00A087",
            "dispersed": "#8491B4",
            "singleton": "#D9DFE8",
        },
        "chrom_colors": [
            "#4DBBD5", "#E64B35", "#00A087", "#3C5488", "#F39B7F",
            "#8491B4", "#91D1C2", "#DC0000", "#7E6148", "#B09C85",
        ],
        "ks_cmap": "plasma_r",
    },
    "science": {
        "palette": {
            "collinear": "#008280",
            "inverted": "#EE0000",
            "seq": "#3B4992",
            "3di": "#BB0021",
            "3di_accent": "#EE0000",
            "highlight": "#BB0021",
            "chr_a": "#3B4992",
            "chr_b": "#008B45",
            "gene_plus": "#3B4992",
            "gene_minus": "#631879",
            "wgd": "#3B4992",
            "tandem": "#EE0000",
            "proximal": "#F59E0B",
            "transposed": "#008B45",
            "dispersed": "#631879",
            "singleton": "#CBD5E1",
        },
        "chrom_colors": [
            "#3B4992", "#EE0000", "#008B45", "#631879", "#008280",
            "#BB0021", "#5F559B", "#A20056", "#808180", "#1B1919",
        ],
        "ks_cmap": "RdYlBu_r",
    },
    "cell": {
        "palette": {
            "collinear": "#0099B4",
            "inverted": "#ED0000",
            "seq": "#00468B",
            "3di": "#FDAF91",
            "3di_accent": "#AD002A",
            "highlight": "#ED0000",
            "chr_a": "#00468B",
            "chr_b": "#42B540",
            "gene_plus": "#00468B",
            "gene_minus": "#925E9F",
            "wgd": "#00468B",
            "tandem": "#ED0000",
            "proximal": "#FDAF91",
            "transposed": "#42B540",
            "dispersed": "#925E9F",
            "singleton": "#ADB6B6",
        },
        "chrom_colors": [
            "#00468B", "#ED0000", "#42B540", "#0099B4", "#925E9F",
            "#FDAF91", "#AD002A", "#ADB6B6", "#1B1919", "#0073C2",
        ],
        "ks_cmap": "coolwarm",
    },
    "pastel": {
        "palette": {
            "collinear": "#66C2A5",
            "inverted": "#FC8D62",
            "seq": "#8DA0CB",
            "3di": "#FFD92F",
            "3di_accent": "#E78AC3",
            "highlight": "#E41A1C",
            "chr_a": "#6B8EAD",
            "chr_b": "#7AA899",
            "gene_plus": "#8DA0CB",
            "gene_minus": "#B3B3B3",
            "wgd": "#66C2A5",
            "tandem": "#FC8D62",
            "proximal": "#FFD92F",
            "transposed": "#8DA0CB",
            "dispersed": "#E78AC3",
            "singleton": "#E5E7EB",
        },
        "chrom_colors": [
            "#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3", "#A6D854",
            "#FFD92F", "#E5C494", "#B3B3B3", "#80B1D3", "#FB8072",
        ],
        "ks_cmap": "cividis_r",
    },
    "mono": {
        "palette": {
            "collinear": "#64748B",
            "inverted": "#DC2626",
            "seq": "#334155",
            "3di": "#DC2626",
            "3di_accent": "#DC2626",
            "highlight": "#DC2626",
            "chr_a": "#334155",
            "chr_b": "#64748B",
            "gene_plus": "#475569",
            "gene_minus": "#94A3B8",
            "wgd": "#1E293B",
            "tandem": "#DC2626",
            "proximal": "#64748B",
            "transposed": "#94A3B8",
            "dispersed": "#CBD5E1",
            "singleton": "#E2E8F0",
        },
        "chrom_colors": [
            "#334155", "#64748B", "#94A3B8", "#475569", "#1E293B",
            "#CBD5E1", "#DC2626", "#78716C", "#52525B", "#A1A1AA",
        ],
        "ks_cmap": "Greys",
    },
}

# Active mutable global palette (updated dynamically by set_active_theme)
PALETTE: Dict[str, str] = dict(THEMES["default"]["palette"])  # type: ignore[arg-type]
CHROM_COLORS: List[str] = list(THEMES["default"]["chrom_colors"])  # type: ignore[arg-type]
ACTIVE_KS_CMAP: str = str(THEMES["default"]["ks_cmap"])

DUP_COLOR_MAP: Dict[str, str] = {}


def _sync_dup_colors() -> None:
    DUP_COLOR_MAP.clear()
    DUP_COLOR_MAP.update(
        {
            "WGD": PALETTE["wgd"],
            "Tandem": PALETTE["tandem"],
            "Proximal": PALETTE["proximal"],
            "Transposed": PALETTE["transposed"],
            "Dispersed": PALETTE["dispersed"],
            "Singleton": PALETTE["singleton"],
        }
    )


_sync_dup_colors()


def parse_color_overrides(spec: Optional[str]) -> Dict[str, str]:
    """Parse 'key1=#hex1,key2=#hex2' into a dict of color overrides."""
    if not spec:
        return {}
    out: Dict[str, str] = {}
    for part in spec.split(","):
        part = part.strip()
        if not part:
            continue
        if "=" not in part:
            raise ValueError(f"Invalid --colors entry '{part}'; expected key=#hex (e.g. collinear=#0077B6).")
        k, v = part.split("=", 1)
        out[k.strip().lower()] = v.strip()
    return out


def set_active_theme(
    theme: str = "default",
    color_overrides: Optional[Dict[str, str]] = None,
    chrom_colors: Optional[Sequence[str]] = None,
    ks_cmap: Optional[str] = None,
    palette_yaml: Optional[str | Path] = None,
) -> None:
    """Apply a built-in journal theme and optional CLI/YAML color overrides globally."""
    global ACTIVE_KS_CMAP
    t_key = theme.lower()
    if t_key not in THEMES:
        raise ValueError(f"Unknown theme '{theme}'. Choose from: {', '.join(THEMES.keys())}")

    base = THEMES[t_key]
    PALETTE.clear()
    PALETTE.update(base["palette"])  # type: ignore[arg-type]
    CHROM_COLORS.clear()
    CHROM_COLORS.extend(base["chrom_colors"])  # type: ignore[arg-type]
    ACTIVE_KS_CMAP = str(base["ks_cmap"])

    if palette_yaml is not None:
        raw = yaml.safe_load(Path(palette_yaml).read_text(encoding="utf-8")) or {}
        if isinstance(raw.get("palette"), dict):
            for k, v in raw["palette"].items():
                PALETTE[str(k).lower()] = str(v)
        if isinstance(raw.get("chrom_colors"), list) and raw["chrom_colors"]:
            CHROM_COLORS.clear()
            CHROM_COLORS.extend(str(c) for c in raw["chrom_colors"])
        if raw.get("ks_cmap"):
            ACTIVE_KS_CMAP = str(raw["ks_cmap"])

    if color_overrides:
        for k, v in color_overrides.items():
            PALETTE[k.lower()] = v

    if chrom_colors:
        CHROM_COLORS.clear()
        CHROM_COLORS.extend(str(c).strip() for c in chrom_colors if str(c).strip())

    if ks_cmap:
        ACTIVE_KS_CMAP = ks_cmap

    _sync_dup_colors()


def get_ks_cmap() -> str:
    """Return the active continuous colormap name for Ks plots."""
    return ACTIVE_KS_CMAP


def apply_publication_style() -> None:
    """Configure Matplotlib rcParams for Nature/Genome Biology-grade editable vector figures."""
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 9.5,
            "text.color": "#1E293B",
            "axes.titlesize": 11.5,
            "axes.titleweight": "bold",
            "axes.titlecolor": "#0F172A",
            "axes.labelsize": 10.0,
            "axes.labelcolor": "#1E293B",
            "axes.edgecolor": "#475569",
            "axes.linewidth": 0.85,
            "axes.axisbelow": True,
            "axes.grid": False,
            "grid.color": "#E2E8F0",
            "grid.linestyle": "--",
            "grid.linewidth": 0.65,
            "grid.alpha": 0.75,
            "xtick.labelsize": 8.6,
            "ytick.labelsize": 8.6,
            "xtick.color": "#334155",
            "ytick.color": "#334155",
            "xtick.direction": "out",
            "ytick.direction": "out",
            "xtick.major.size": 3.5,
            "ytick.major.size": 3.5,
            "xtick.major.width": 0.8,
            "ytick.major.width": 0.8,
            "legend.fontsize": 8.4,
            "legend.frameon": False,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "figure.facecolor": "#FFFFFF",
            "axes.facecolor": "#FFFFFF",
            "pdf.fonttype": 42,       # TrueType embedded text (editable in Illustrator)
            "ps.fonttype": 42,
            "svg.fonttype": "none",   # Keep SVG text as editable <text> elements
            "savefig.dpi": 300,
            "savefig.bbox": "tight",
            "savefig.pad_inches": 0.16,
        }
    )


def style_colorbar(cbar: object, label: str) -> None:
    """Apply clean, slim editorial styling to a Matplotlib colorbar."""
    cbar.set_label(label, fontsize=9.2, color="#1E293B", labelpad=6)  # type: ignore[attr-defined]
    cbar.outline.set_edgecolor("#94A3B8")  # type: ignore[attr-defined]
    cbar.outline.set_linewidth(0.65)  # type: ignore[attr-defined]
    cbar.ax.tick_params(labelsize=8.2, width=0.65, length=3.0, colors="#334155")  # type: ignore[attr-defined]


def save_figure(
    fig: plt.Figure,
    out_prefix: str | Path,
    formats: Sequence[str] = ("svg", "pdf"),
    dpi: int = 300,
) -> List[Path]:
    """Save a Matplotlib figure to one or more formats and close it cleanly."""
    prefix = Path(out_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    written: List[Path] = []
    for fmt in formats:
        ext = fmt.lower().lstrip(".")
        target = prefix.with_suffix(f".{ext}")
        fig.savefig(target, format=ext, dpi=dpi, bbox_inches="tight", pad_inches=0.12)
        written.append(target)
    plt.close(fig)
    return written
