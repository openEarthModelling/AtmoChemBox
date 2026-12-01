#!/usr/bin/env python3
"""Figure 5, the species-level isoprene reaction-flux network (Sect. 3.3.4).

    python scripts/fig5.py [--out DIR] [--rates RUN/all_reaction_rates.csv]

Without --rates the network is drawn from the archived edge table
source_data/fig5_flux_edges.csv. With it fig5_edges.py computes the edges from
the recorded rates of that run and writes the table to
DIR/source_data/fig5_flux_edges.csv. The graph goes to DIR/figures/Fig5.{dot,svg,png,pdf}.

Needs the ``dot`` (Graphviz) and ``rsvg-convert`` executables on PATH.
"""
from __future__ import annotations

import argparse
import html
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

import fig5_edges


FAMILY_COLORS = {
    "isoprene": "#272727",
    "ro2": "#7884B4",
    "isopooh": "#77D7D1",
    "iepox": "#E9A6A1",
    "hpald": "#E6D8A8",
    "nitrate": "#B9A7E8",
    "radical": "#B64342",
    "product": "#D8D8D8",
}
RADICALS = frozenset({"OH", "HO2", "NO", "NO2", "CH3O2"})
FONT_DARK = "#272727"
FONT_LIGHT = "#FFFFFF"
PAPER = Path(__file__).resolve().parents[1]
ARCHIVED_EDGES = PAPER / "source_data" / "fig5_flux_edges.csv"

# Layout copied from the original core RPA DOT output. These are visual
# generation ranks, not data values; edge weights still come from source_data.
RANKS = [
    ["C5H8"],
    ["CISOPA", "CISOPC", "ISOP34O2", "NISOPO2", "TISOPA", "TISOPC"],
    ["ISOP34OOH", "ISOPAO2", "ISOPBO2", "ISOPCO2", "ISOPDO2", "NISOPOOH"],
    ["ISOPAOOH", "ISOPBOOH", "ISOPCOOH", "ISOPDOOH"],
    ["IEPOXA", "IEPOXB", "IEPOXC"],
]

# Edge order preserves the original Graphviz routing closely. Missing edges are
# ignored and any new source-data rows are appended deterministically.
CORE_SPECIES = tuple(sp for rank in RANKS for sp in rank)
EDGE_ORDER = [
    ("ISOPAO2", "ISOPAOOH"),
    ("ISOPBO2", "ISOPBOOH"),
    ("ISOPBOOH", "ISOPBO2"),
    ("ISOPCO2", "ISOPCOOH"),
    ("ISOPDO2", "ISOPDOOH"),
    ("C5H8", "NISOPO2"),
    ("NISOPO2", "NISOPOOH"),
    ("ISOPAOOH", "IEPOXA"),
    ("ISOPAOOH", "ISOPAO2"),
    ("ISOPBOOH", "IEPOXB"),
    ("ISOPCOOH", "IEPOXC"),
    ("ISOPCOOH", "ISOPCO2"),
    ("ISOPDOOH", "IEPOXB"),
    ("ISOPDOOH", "ISOPDO2"),
    ("C5H8", "CISOPA"),
    ("C5H8", "TISOPA"),
    ("C5H8", "CISOPC"),
    ("C5H8", "TISOPC"),
    ("C5H8", "ISOP34O2"),
    ("CISOPA", "ISOPBO2"),
    ("TISOPA", "ISOPBO2"),
    ("TISOPA", "ISOPAO2"),
    ("CISOPC", "ISOPDO2"),
    ("TISOPC", "ISOPDO2"),
    ("TISOPC", "ISOPCO2"),
    ("ISOPBO2", "CISOPA"),
    ("ISOPBO2", "TISOPA"),
    ("ISOPAO2", "TISOPA"),
    ("ISOPDO2", "CISOPC"),
    ("ISOPDO2", "TISOPC"),
    ("ISOPCO2", "TISOPC"),
    ("ISOP34O2", "ISOP34OOH"),
]


def _node_family(sp: str) -> str:
    if sp == "C5H8":
        return "isoprene"
    if sp in RADICALS:
        return "radical"
    if "NO3" in sp:
        return "nitrate"
    if "HPALD" in sp:
        return "hpald"
    if sp.startswith("IEPOX") or sp == "HIEPOXB":
        return "iepox"
    if sp.endswith("OOH"):
        return "isopooh"
    if sp.endswith("O2"):
        return "ro2"
    return "product"


def _font_color(hex_color: str) -> str:
    color = hex_color.lstrip("#")
    red, green, blue = (int(color[i:i + 2], 16) for i in (0, 2, 4))
    luminance = 0.299 * red + 0.587 * green + 0.114 * blue
    return FONT_LIGHT if luminance < 128 else FONT_DARK


def _keep_original_edge_set(
    df: pd.DataFrame,
    edge_set: list[tuple[str, str]] | tuple[tuple[str, str], ...] = EDGE_ORDER,
) -> pd.DataFrame:
    allowed = {(src, dst) for src, dst in edge_set}
    mask = [(str(row["from"]), str(row["to"])) in allowed for _, row in df.iterrows()]
    return df.loc[mask].copy()


def _clip_display_edges_to_nonnegative_node_net(
    df: pd.DataFrame,
    exempt_nodes: set[str] | frozenset[str] = frozenset({"C5H8"}),
) -> pd.DataFrame:
    """Scale displayed outgoing edges so visible intermediates are not net-negative.

    The raw recorded ROP remains in ``raw_*`` columns. The graph uses the
    clipped ``ppbv_h`` and ``avg_rop_kmol_m3_s`` columns for labels and widths.
    """
    out = df.copy()
    if "raw_ppbv_h" not in out.columns:
        out["raw_ppbv_h"] = out["ppbv_h"]
    if "raw_avg_rop_kmol_m3_s" not in out.columns:
        out["raw_avg_rop_kmol_m3_s"] = out["avg_rop_kmol_m3_s"]
    if "raw_molec_cm3_s" not in out.columns and "molec_cm3_s" in out.columns:
        out["raw_molec_cm3_s"] = out["molec_cm3_s"]

    for _ in range(max(1, len(out) * 2)):
        changed = False
        nodes = sorted(set(out["from"]).union(out["to"]))
        for node in nodes:
            if node in exempt_nodes:
                continue
            incoming = float(out.loc[out["to"].eq(node), "ppbv_h"].sum())
            outgoing_mask = out["from"].eq(node)
            outgoing = float(out.loc[outgoing_mask, "ppbv_h"].sum())
            if incoming > 0 and outgoing > incoming:
                scale = incoming / outgoing
                out.loc[outgoing_mask, "ppbv_h"] *= scale
                out.loc[outgoing_mask, "avg_rop_kmol_m3_s"] *= scale
                if "molec_cm3_s" in out.columns:
                    out.loc[outgoing_mask, "molec_cm3_s"] *= scale
                changed = True
        if not changed:
            break
    return out


def _public_edge_table(df: pd.DataFrame) -> pd.DataFrame:
    """Return the figure source-data table with display values only."""
    raw_cols = [col for col in df.columns if str(col).startswith("raw_")]
    return df.drop(columns=raw_cols)


def edges(rates_csv: Path | str | None = None, source_csv: Path | str | None = None,
          time_window_h: tuple[float, float] | None = None) -> pd.DataFrame:
    """The edges of the network with the columns the graph needs.

    Without ``rates_csv`` the edges are the archived table. With it they are
    computed from that run (see ``_edges_from_rate_table``) and written to
    ``source_csv``.
    """
    if rates_csv is None:
        df = pd.read_csv(ARCHIVED_EDGES)
    else:
        df = _edges_from_rate_table(rates_csv, source_csv, time_window_h)
    required = {"from", "to", "avg_rop_kmol_m3_s", "ppbv_h"}
    missing = required.difference(df.columns)
    if missing:
        raise KeyError(f"the edge table of Figure 5 lacks the columns {sorted(missing)}")
    for col in ("avg_rop_kmol_m3_s", "ppbv_h"):
        df[col] = pd.to_numeric(df[col], errors="raise")
    return df


def _edges_from_rate_table(rates_csv: Path | str, source_csv: Path | str | None,
                           time_window_h: tuple[float, float] | None) -> pd.DataFrame:
    """Edges of the core network from all_reaction_rates.csv of a run.

    The time mean of each recorded net rate of progress over ``time_window_h``
    (default 0 to 6 h) gives the edges (fig5_edges.py); those outside EDGE_ORDER
    are dropped and a few are scaled for display so that no intermediate loses
    more than it gains (``_clip_display_edges_to_nonnegative_node_net``). The
    table written to ``source_csv`` holds the display values.
    """
    rates_csv = Path(rates_csv)
    if not rates_csv.is_file():
        raise FileNotFoundError(f"all_reaction_rates.csv not found: {rates_csv}")
    time_window_h = time_window_h or fig5_edges.DEFAULT_TIME_WINDOW_H
    edges = fig5_edges.compute_visible_edges_from_rate_table(
        pd.read_csv(rates_csv), CORE_SPECIES, time_window_h)
    edges = _keep_original_edge_set(edges)
    if edges.empty:
        return edges
    start_h, end_h = time_window_h
    edges["molec_cm3_s"] = edges["ppbv_h"] * fig5_edges.M_AIR / 1e9 / 3600.0
    edges = _clip_display_edges_to_nonnegative_node_net(edges)
    edges.insert(0, "source_scope", f"core_{start_h:g}_{end_h:g}h_recorded_rop_display_nonnegative_net")
    edges = _public_edge_table(edges)
    if source_csv is not None:
        out_csv = Path(source_csv)
        out_csv.parent.mkdir(parents=True, exist_ok=True)
        edges.to_csv(out_csv, index=False)
    return edges


def ordered_edges(df: pd.DataFrame) -> pd.DataFrame:
    order = {edge: i for i, edge in enumerate(EDGE_ORDER)}
    n = len(order)
    ranked = df.assign(
        _order=[
            order.get((str(row["from"]), str(row["to"])), n + i)
            for i, row in df.iterrows()
        ]
    )
    return ranked.sort_values("_order", kind="stable").drop(columns="_order")


def build_dot_source(df: pd.DataFrame) -> str:
    df = ordered_edges(df)
    nodes = sorted(set(df["from"]).union(df["to"]))
    weights = df["avg_rop_kmol_m3_s"].to_numpy(dtype=float)
    log_w = np.log10(weights)
    log_min = float(log_w.min())
    log_max = float(log_w.max())
    span = log_max - log_min if log_max > log_min else 1.0

    lines = [
        "digraph flux {",
        "  rankdir=LR;",
        "  graph [bgcolor=\"white\", pad=\"0.02\", margin=\"0.035,0.035\", ranksep=\"0.46\", nodesep=\"0.16\"];",
        '  node [shape=ellipse, style=filled, fontname="Helvetica", fontsize=14, color="#272727", penwidth=1.0];',
        '  edge [fontname="Helvetica", fontsize=14, color="#272727", fontcolor="#272727"];',
    ]

    emitted = set()
    for rank in RANKS:
        members = [sp for sp in rank if sp in nodes]
        if members:
            emitted.update(members)
            quoted = " ".join(f'"{sp}"' for sp in members)
            lines.append(f"  {{ rank=same; {quoted}; }}")
    unranked = sorted(set(nodes).difference(emitted))
    if unranked:
        quoted = " ".join(f'"{sp}"' for sp in unranked)
        lines.append(f"  {{ rank=same; {quoted}; }}")

    for sp in nodes:
        color = FAMILY_COLORS.get(_node_family(sp), "#dddddd")
        font_color = _font_color(color)
        lines.append(f'  "{sp}" [fillcolor="{color}", fontcolor="{font_color}"];')

    for row in df.to_dict("records"):
        src = str(row["from"])
        dst = str(row["to"])
        w = float(row["avg_rop_kmol_m3_s"])
        ppbv_h = float(row["ppbv_h"])
        t = (np.log10(w) - log_min) / span if span > 0 else 1.0
        penwidth = 0.5 + 3.0 * float(t)
        lines.append(
            f'  "{src}" -> "{dst}" '
            f'[penwidth={penwidth:.2f}, label="{ppbv_h:.2g}"];'
        )

    lines.append("}")
    return "\n".join(lines) + "\n"


def _extract_svg_size(svg_text: str) -> tuple[float, float]:
    viewbox = re.search(r'viewBox="[^"]*?[^0-9.-]([0-9.]+)\s+([0-9.]+)"', svg_text)
    if viewbox:
        return float(viewbox.group(1)), float(viewbox.group(2))
    width = re.search(r'<svg[^>]*\swidth="([0-9.]+)pt"', svg_text)
    height = re.search(r'<svg[^>]*\sheight="([0-9.]+)pt"', svg_text)
    if not width or not height:
        raise ValueError("Could not determine SVG canvas size")
    return float(width.group(1)), float(height.group(1))


def _svg_viewbox(svg_text: str) -> tuple[float, float, float, float]:
    match = re.search(r'viewBox="([0-9.\-]+)\s+([0-9.\-]+)\s+([0-9.]+)\s+([0-9.]+)"', svg_text)
    if not match:
        width, height = _extract_svg_size(svg_text)
        return 0.0, 0.0, width, height
    return tuple(float(match.group(i)) for i in range(1, 5))


def _extend_svg_canvas(svg_text: str, extra_h: float) -> str:
    min_x, min_y, width, height = _svg_viewbox(svg_text)
    new_height = height + extra_h
    out = re.sub(
        r'height="([0-9.]+)pt"',
        lambda m: f'height="{float(m.group(1)) + extra_h:.0f}pt"',
        svg_text,
        count=1,
    )
    out = re.sub(
        r'viewBox="[0-9.\-]+\s+[0-9.\-]+\s+[0-9.]+\s+[0-9.]+"',
        f'viewBox="{min_x:.2f} {min_y:.2f} {width:.2f} {new_height:.2f}"',
        out,
        count=1,
    )
    background = (
        f'<rect x="{min_x:.2f}" y="{min_y:.2f}" width="{width:.2f}" height="{new_height:.2f}" '
        'fill="#FFFFFF"/>'
    )
    return re.sub(r'(<svg[^>]*>)', r'\1\n' + background, out, count=1)


def _svg_text(x: float, y: float, text: str, size: int = 9, weight: str | None = None) -> str:
    attrs = f'x="{x:.1f}" y="{y:.1f}" font-family="Helvetica,sans-Serif" font-size="{size}"'
    if weight:
        attrs += f' font-weight="{weight}"'
    return f'<text {attrs} fill="#272727">{html.escape(text)}</text>'


def _unit_text(x: float, y: float, prefix: str = "") -> str:
    return (
        f'<text x="{x:.1f}" y="{y:.1f}" font-family="Helvetica,sans-Serif" '
        'font-size="14" fill="#272727">'
        f'{html.escape(prefix)}ppbv h<tspan baseline-shift="super" font-size="10">-1</tspan>'
        '</text>'
    )


def _inset_svg(svg_text: str) -> str:
    min_x, min_y, width, height = _svg_viewbox(svg_text)
    box_w = min(470.0, width - 20.0)
    box_h = 118.0
    svg_text = _extend_svg_canvas(svg_text, box_h + 10.0)
    x0 = min_x + width - box_w - 10.0
    y0 = min_y + height + 5.0

    lines = [
        '<g id="observable_map_inset">',
        f'<rect x="{x0:.1f}" y="{y0:.1f}" width="{box_w:.1f}" height="{box_h:.1f}" '
        'rx="3" ry="3" fill="#FFFFFF" fill-opacity="0.95" stroke="#767676" stroke-width="0.8"/>',
        _svg_text(x0 + 10, y0 + 20, "Key", size=14, weight="bold"),
        _svg_text(x0 + 118, y0 + 20, "Observable map", size=14, weight="bold"),
        _unit_text(x0 + 118, y0 + 104, prefix="Unit: "),
    ]
    swatches = [
        ("isoprene", "C5H8", 0),
        ("product", "adduct", 1),
        ("ro2", "RO2", 2),
        ("isopooh", "ISOPOOH", 3),
        ("iepox", "IEPOX", 4),
    ]
    for family, label, row in swatches:
        sx = x0 + 10
        sy = y0 + 32 + row * 14
        lines.append(
            f'<rect x="{sx:.1f}" y="{sy:.1f}" width="8" height="8" '
            f'fill="{FAMILY_COLORS[family]}" stroke="#767676" stroke-width="0.4"/>'
        )
        lines.append(_svg_text(sx + 12, sy + 8.5, label, size=14))

    y = y0 + 39
    map_lines = [
        "ISOPOOH: ISOP34OOH, ISOPAOOH, ISOPBOOH",
        "ISOPCOOH, ISOPDOOH, NISOPOOH",
        "IEPOX: IEPOXA, IEPOXB, IEPOXC",
    ]
    for line in map_lines:
        lines.append(_svg_text(x0 + 118, y, line, size=14))
        y += 16
    lines.append("</g>")

    return svg_text.replace("</svg>", "\n" + "\n".join(lines) + "\n</svg>")


def render_dot(dot_source: str, out_dir: str | Path, stem: str = "Fig5"):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    dot_path = out / f"{stem}.dot"
    dot_path.write_text(dot_source)
    if shutil.which("dot") is None:
        raise RuntimeError("Graphviz 'dot' executable not found")
    svg_path = out / f"{stem}.svg"
    subprocess.run(["dot", "-Tsvg", str(dot_path), "-o", str(svg_path)], check=True)
    svg_path.write_text(_inset_svg(svg_path.read_text()))
    if shutil.which("rsvg-convert") is None:
        raise RuntimeError("rsvg-convert executable not found")
    subprocess.run(
        ["rsvg-convert", "-f", "png", "-z", "4", "-o", str(out / f"{stem}.png"), str(svg_path)],
        check=True,
    )
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(out / f"{stem}.pdf"), str(svg_path)], check=True)
    return dot_path


def make(out_dir: str | Path, rates_csv: Path | str | None = None,
         time_window_h: tuple[float, float] | None = None):
    """Draw Figure 5 to OUT_DIR/figures; with a rate table also write
    OUT_DIR/source_data/fig5_flux_edges.csv."""
    out_dir = Path(out_dir)
    source_csv = out_dir / "source_data" / "fig5_flux_edges.csv" if rates_csv else None
    dot_source = build_dot_source(edges(rates_csv, source_csv, time_window_h))
    dot_path = render_dot(dot_source, out_dir / "figures", stem="Fig5")
    print(f"Figure 5 -> {dot_path.parent}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", type=Path, default=PAPER / "regenerated",
                        help="Directory for figures/Fig5.* and source_data/fig5_flux_edges.csv")
    parser.add_argument("--rates", default=None,
                        help="all_reaction_rates.csv of a run: compute the edges from it "
                             "(default: draw from the archived edge table)")
    parser.add_argument("--time-window", nargs=2, type=float, default=None, metavar=("H0", "H1"),
                        help="Averaging window in hours (default: 0 6)")
    args = parser.parse_args()
    make(args.out, args.rates, tuple(args.time_window) if args.time_window else None)


if __name__ == "__main__":
    main()
