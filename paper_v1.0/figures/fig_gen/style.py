"""Shared publication style for the §4.1 figures (Nature/GMD-leaning, matplotlib).

Applied identically across fig_4_1..4_4:
  * one restrained, semantically consistent palette
    (blue = simulated quantity / NO, red = analytical reference / NO2,
     green = O3 signature, grey = neutral / ensemble / night shading);
  * editable vector text — pdf.fonttype=42, svg.fonttype="none";
  * top and right spines removed;
  * single-column journal width (~89 mm).
"""
from pathlib import Path
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

COLORS = {
    "sim":   "#0F4D92",   # blue_main — simulated series / NO
    "ref":   "#B64342",   # red_strong — analytical reference / NO2
    "o3":    "#2E8B57",   # readable green — O3 signature line
    "ens":   "#3775BA",   # blue_secondary — ensemble traces (fig 4.1)
    "night": "#CFCECE",   # neutral_light — night shading
    "txt":   "#272727",   # neutral_black — annotations
}

# Single-column journal width (89 mm ≈ 3.5 in)
COL_W = 3.5
COL_H = COL_W * 0.74     # ~65 mm, single-panel aspect


def apply_style(font_size: int = 8):
    """Apply the figure rcParams once, before creating any axes."""
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
        "font.size": font_size,
        "axes.labelsize": font_size,
        "axes.titlesize": font_size,
        "xtick.labelsize": font_size - 1,
        "ytick.labelsize": font_size - 1,
        "legend.fontsize": font_size - 1,
        "axes.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "xtick.major.size": 3.0,
        "ytick.major.size": 3.0,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "legend.frameon": False,
        "pdf.fonttype": 42,      # editable TrueType text in PDF
        "ps.fonttype": 42,
        "svg.fonttype": "none",  # editable <text> in SVG
        "savefig.dpi": 600,
        "figure.dpi": 120,
    })


def shade_night(ax, t, is_night=None, alpha: float = 0.35):
    """Shade night windows (outside 06:00–18:00 local) behind the curve.

    Full vertical extent via the x-axis transform. If `is_night` is given
    (e.g. from a `daytime` column), it overrides the time-of-day rule.
    """
    t = np.asarray(t, dtype=float)
    if is_night is None:
        hour = (t * 24.0) % 24.0
        is_night = (hour < 6.0) | (hour > 18.0)
    ax.fill_between(t, 0, 1, where=np.asarray(is_night, dtype=bool),
                    color=COLORS["night"], alpha=alpha,
                    transform=ax.get_xaxis_transform(),
                    linewidth=0, step="mid")


def save_fig(fig, name: str, out_dir):
    """Save figure as PDF (primary) + PNG (preview) + SVG (editable)."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png", "svg"):
        fig.savefig(out / f"{name}.{ext}", bbox_inches="tight")
    plt.close(fig)
