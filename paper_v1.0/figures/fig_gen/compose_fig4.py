#!/usr/bin/env python3
"""Compose the four §4.1 figures into one 2x2 panel figure with (a)-(d) labels.

Stitches the already-rendered per-figure PNGs into a single double-column
composite. It does NOT re-render from source data — it only tiles the existing
images and adds bold panel labels.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from PIL import Image

from style import apply_style, COL_W, COL_H
import data_io

# (source PNG, panel label) — row-major: (a)(b) top, (c)(d) bottom
PANELS = [
    ("fig_4_1_chapman_ss.png", "(a)"),
    ("fig_4_2_leighton.png",   "(b)"),
    ("fig_4_3_o3_diurnal.png", "(c)"),
    ("fig_4_4_nox_diurnal.png", "(d)"),
]


def make(out_dir: str = None):
    apply_style()
    out_dir = out_dir or str(data_io.OUT)
    src = Path(data_io.OUT)

    fig, axes = plt.subplots(2, 2, figsize=(2 * COL_W, 2 * COL_H))
    for ax, (name, label) in zip(axes.flat, PANELS):
        ax.imshow(Image.open(src / name), aspect="auto")
        ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values():
            s.set_visible(False)
        # Bold panel label, top-left, just above each panel (Nature style)
        ax.set_title(label, loc="left", fontsize=9, fontweight="bold", pad=3)

    # Compact: minimal inter-panel gaps, small outer margins
    fig.subplots_adjust(left=0.01, right=0.99, top=0.95, bottom=0.01,
                        wspace=0.03, hspace=0.12)

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png", "svg"):
        fig.savefig(out / f"fig_4_combined.{ext}",
                    bbox_inches="tight", dpi=600)
    plt.close(fig)
    print(f"fig_4_combined (2x2 of {len(PANELS)} PNGs) -> {out_dir}")


if __name__ == "__main__":
    make()
