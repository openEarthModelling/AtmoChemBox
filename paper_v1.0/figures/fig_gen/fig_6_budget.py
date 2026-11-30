#!/usr/bin/env python3
"""Fig. 6 budget audit graph for the isoprene MCM stress test.

This figure keeps the readable core-species reaction network while auditing
each displayed species against the complete archived ROP table. Visible edges
are selected core-to-core contributors; node budgets use the first 0-6 h of
``all_reaction_rates.csv`` when available.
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

import data_io
from fig_6_flux_graph import (
    EDGE_ORDER,
    FAMILY_COLORS,
    RANKS,
    _extract_svg_size,
    _font_color,
    _node_family,
    _svg_text,
)


PAPER_ROOT = Path(__file__).resolve().parents[2]
AVG_ROP_CSV = (
    PAPER_ROOT
    / "data"
    / "isoprene_mcm_sec4-2"
    / "sim_isoprene_constrained_nodil_allspec"
    / "rpa"
    / "avg_rop.csv"
)
CONCENTRATIONS_CSV = (
    PAPER_ROOT
    / "data"
    / "isoprene_mcm_sec4-2"
    / "sim_isoprene_constrained_nodil_allspec"
    / "all_species_concentrations.csv"
)
ALL_REACTION_RATES_CSV = (
    PAPER_ROOT
    / "data"
    / "isoprene_mcm_sec4-2"
    / "sim_isoprene_constrained_nodil_allspec"
    / "all_reaction_rates.csv"
)
SOURCE_DATA_CSV = data_io.SOURCE / "fig_6_budget_data.csv"
DEFAULT_TIME_WINDOW_H = (0.0, 6.0)

AVOGADRO = 6.02214076e23
R_GAS = 8.314462618
REPLAY_T = 298.15
REPLAY_P = 101325.0
M_AIR = 2.461e19

CORE_SPECIES = tuple(sp for rank in RANKS for sp in rank)
TOKEN_RE = re.compile(r"^(?:(?P<coef>\d+(?:\.\d+)?)\s*)?(?P<species>[A-Za-z][A-Za-z0-9_]*)$")
ROP_COLUMN_RE = re.compile(r"^ROP_Rxn_(?P<index>\d+)_(?P<equation>.+)$")


def rop_to_ppbv_h(avg_rop_kmol_m3_s):
    """Convert ROP from kmol m^-3 s^-1 to ppbv h^-1."""
    values = np.asarray(avg_rop_kmol_m3_s, dtype=float)
    c_total_kmol_m3 = REPLAY_P / (R_GAS * REPLAY_T) / 1e3
    converted = values / c_total_kmol_m3 * 1e9 * 3600.0
    if isinstance(avg_rop_kmol_m3_s, pd.Series):
        return pd.Series(converted, index=avg_rop_kmol_m3_s.index, name=avg_rop_kmol_m3_s.name)
    return converted


def molec_cm3_to_ppbv(values):
    return np.asarray(values, dtype=float) / M_AIR * 1e9


def _parse_side(side: str) -> dict[str, float]:
    side = side.replace("(+M)", "")
    stoich: dict[str, float] = {}
    for raw in side.split("+"):
        token = raw.strip()
        if not token:
            continue
        match = TOKEN_RE.match(token)
        if not match:
            raise ValueError(f"Could not parse species token {token!r} in {side!r}")
        species = match.group("species")
        coef = float(match.group("coef") or 1.0)
        stoich[species] = stoich.get(species, 0.0) + coef
    return stoich


def parse_equation(equation: str) -> tuple[dict[str, float], dict[str, float]]:
    """Parse ``reactants => products`` into stoichiometric dictionaries."""
    if "=>" in equation:
        lhs, rhs = equation.split("=>", 1)
    elif "=" in equation:
        lhs, rhs = equation.split("=", 1)
    else:
        raise ValueError(f"Reaction equation lacks '=>': {equation!r}")
    return _parse_side(lhs), _parse_side(rhs)


def _time_window_bounds_s(time_window_h: tuple[float, float] | None) -> tuple[float, float] | None:
    if time_window_h is None:
        return None
    start_h, end_h = time_window_h
    if end_h <= start_h:
        raise ValueError("time window end must be greater than start")
    return float(start_h) * 3600.0, float(end_h) * 3600.0


def _slice_time_window(
    table: pd.DataFrame,
    time_window_h: tuple[float, float] | None = DEFAULT_TIME_WINDOW_H,
) -> pd.DataFrame:
    if "time" not in table.columns:
        raise KeyError("table missing 'time' column")
    bounds = _time_window_bounds_s(time_window_h)
    if bounds is None:
        out = table.copy()
    else:
        start_s, end_s = bounds
        out = table.loc[(table["time"] >= start_s) & (table["time"] <= end_s)].copy()
    if len(out) < 2:
        raise ValueError("time window must contain at least two output rows")
    return out


def _duration_h(
    concentrations: pd.DataFrame,
    time_window_h: tuple[float, float] | None = DEFAULT_TIME_WINDOW_H,
) -> float:
    concentrations = _slice_time_window(concentrations, time_window_h)
    duration_s = float(concentrations["time"].iloc[-1] - concentrations["time"].iloc[0])
    if duration_s <= 0:
        raise ValueError("concentration table duration must be positive")
    return duration_s / 3600.0


def _concentration_endpoints(
    concentrations: pd.DataFrame,
    species_name: str,
    time_window_h: tuple[float, float] | None = DEFAULT_TIME_WINDOW_H,
) -> tuple[float, float, float]:
    if species_name not in concentrations.columns:
        raise KeyError(f"concentration table missing species column {species_name!r}")
    window = _slice_time_window(concentrations, time_window_h)
    duration_h = _duration_h(window, None)
    start_ppbv = float(molec_cm3_to_ppbv(window[species_name].iloc[0]))
    end_ppbv = float(molec_cm3_to_ppbv(window[species_name].iloc[-1]))
    return start_ppbv, end_ppbv, duration_h


def _budget_row(
    sp: str,
    budget_source: str,
    production_value: float,
    loss_value: float,
    start_ppbv: float,
    end_ppbv: float,
    duration_h: float,
) -> dict[str, float | str | bool]:
    trend = (end_ppbv - start_ppbv) / duration_h
    raw_net = production_value - loss_value
    net = max(raw_net, 0.0)
    scale = max(abs(production_value), abs(loss_value), 1.0)
    tolerance = max(0.05, 0.02 * scale)
    raw_residual = raw_net - trend
    residual = net - trend
    return {
        "species": sp,
        "family": _node_family(sp),
        "budget_source": budget_source,
        "production_ppbv_h": production_value,
        "loss_ppbv_h": loss_value,
        "raw_net_ppbv_h": raw_net,
        "net_ppbv_h": net,
        "net_clipped_for_display": bool(raw_net < 0),
        "trend_ppbv_h": trend,
        "raw_residual_ppbv_h": raw_residual,
        "residual_ppbv_h": residual,
        "residual_abs_ppbv_h": abs(raw_residual),
        "budget_tolerance_ppbv_h": tolerance,
        "budget_status": "closed" if abs(raw_residual) < tolerance else "flagged",
        "start_ppbv": start_ppbv,
        "end_ppbv": end_ppbv,
        "duration_h": duration_h,
    }


def compute_species_budgets(
    avg_rop: pd.DataFrame,
    concentrations: pd.DataFrame,
    species: list[str] | tuple[str, ...] = CORE_SPECIES,
    time_window_h: tuple[float, float] | None = DEFAULT_TIME_WINDOW_H,
) -> pd.DataFrame:
    """Compute production, loss, net, trend, and residual for core species."""
    required = {"equation", "avg_rop_kmol_m3_s"}
    missing = required.difference(avg_rop.columns)
    if missing:
        raise KeyError(f"avg_rop table missing columns: {sorted(missing)}")

    species = tuple(species)
    production = {sp: 0.0 for sp in species}
    loss = {sp: 0.0 for sp in species}

    for row in avg_rop.to_dict("records"):
        rop = float(row["avg_rop_kmol_m3_s"])
        ppbv_h = float(rop_to_ppbv_h(rop))
        reactants, products = parse_equation(str(row["equation"]))
        for sp in species:
            if sp in products:
                production[sp] += ppbv_h * products[sp]
            if sp in reactants:
                loss[sp] += ppbv_h * reactants[sp]

    rows = []
    for sp in species:
        start_ppbv, end_ppbv, duration_h = _concentration_endpoints(concentrations, sp, time_window_h)
        rows.append(_budget_row(sp, "replayed_avg_rop", production[sp], loss[sp], start_ppbv, end_ppbv, duration_h))
    return pd.DataFrame(rows)


def _rop_molec_cm3_s_to_ppbv_h(values):
    converted = np.asarray(values, dtype=float) / M_AIR * 1e9 * 3600.0
    if isinstance(values, pd.Series):
        return pd.Series(converted, index=values.index, name=values.name)
    return converted


def _ppbv_h_to_rop_kmol_m3_s(values):
    converted = np.asarray(values, dtype=float) / 1e9 / 3600.0 * (REPLAY_P / (R_GAS * REPLAY_T) / 1e3)
    if isinstance(values, pd.Series):
        return pd.Series(converted, index=values.index, name=values.name)
    return converted


def _time_average(values: pd.Series, time_s: pd.Series) -> float:
    values_arr = values.to_numpy(dtype=float)
    time_arr = time_s.to_numpy(dtype=float)
    duration_s = float(time_arr[-1] - time_arr[0])
    if duration_s <= 0:
        raise ValueError("rate table duration must be positive")
    return float(np.trapezoid(values_arr, time_arr) / duration_s)


def _iter_rate_columns(rate_table: pd.DataFrame):
    for col in rate_table.columns:
        match = ROP_COLUMN_RE.match(str(col))
        if match:
            yield int(match.group("index")), match.group("equation"), col


def compute_species_budgets_from_rate_table(
    rate_table: pd.DataFrame,
    concentrations: pd.DataFrame,
    species: list[str] | tuple[str, ...] = CORE_SPECIES,
    time_window_h: tuple[float, float] | None = DEFAULT_TIME_WINDOW_H,
) -> pd.DataFrame:
    """Compute budgets from simulation-recorded all-reaction ROP time series.

    The simulator writes ROP columns in molec cm^-3 s^-1. For each reaction we
    time-average the recorded net ROP and split each species contribution into
    production or loss based on the sign of stoichiometric net contribution.
    """
    if "time" not in rate_table.columns:
        raise KeyError("all-reaction rate table missing 'time' column")

    rate_window = _slice_time_window(rate_table, time_window_h)
    species = tuple(species)
    production = {sp: 0.0 for sp in species}
    loss = {sp: 0.0 for sp in species}
    time_s = rate_window["time"]

    n_rate_cols = 0
    for _, equation, col in _iter_rate_columns(rate_window):
        n_rate_cols += 1
        reactants, products = parse_equation(equation)
        avg_ppbv_h = float(_rop_molec_cm3_s_to_ppbv_h(_time_average(rate_window[col], time_s)))
        for sp in species:
            net_stoich = products.get(sp, 0.0) - reactants.get(sp, 0.0)
            contribution = avg_ppbv_h * net_stoich
            if contribution > 0:
                production[sp] += contribution
            elif contribution < 0:
                loss[sp] += -contribution

    if n_rate_cols == 0:
        raise ValueError("all-reaction rate table contains no ROP_Rxn_* columns")

    rows = []
    for sp in species:
        start_ppbv, end_ppbv, duration_h = _concentration_endpoints(concentrations, sp, time_window_h)
        rows.append(_budget_row(sp, "all_reaction_rates", production[sp], loss[sp], start_ppbv, end_ppbv, duration_h))
    return pd.DataFrame(rows)


def compute_preferred_species_budgets(
    avg_rop: pd.DataFrame,
    concentrations: pd.DataFrame,
    all_reaction_rates: pd.DataFrame | None = None,
    species: list[str] | tuple[str, ...] = CORE_SPECIES,
    time_window_h: tuple[float, float] | None = DEFAULT_TIME_WINDOW_H,
) -> pd.DataFrame:
    """Use simulation-recorded full ROP when available, otherwise replay data."""
    if all_reaction_rates is not None:
        return compute_species_budgets_from_rate_table(all_reaction_rates, concentrations, species, time_window_h)
    return compute_species_budgets(avg_rop, concentrations, species, time_window_h)


def compute_visible_edges(
    avg_rop: pd.DataFrame,
    node_set: list[str] | tuple[str, ...] = CORE_SPECIES,
) -> pd.DataFrame:
    """Aggregate positive gross core-to-core ROP edges without reciprocal netting."""
    nodes = frozenset(node_set)
    edges: dict[tuple[str, str], float] = {}
    for row in avg_rop.to_dict("records"):
        rop = float(row["avg_rop_kmol_m3_s"])
        if rop <= 0:
            continue
        reactants, products = parse_equation(str(row["equation"]))
        r_nodes = [sp for sp in reactants if sp in nodes]
        p_nodes = [sp for sp in products if sp in nodes]
        for src in r_nodes:
            for dst in p_nodes:
                if src == dst:
                    continue
                key = (src, dst)
                edges[key] = edges.get(key, 0.0) + rop

    if not edges:
        return pd.DataFrame(columns=["from", "to", "avg_rop_kmol_m3_s", "ppbv_h", "frac_of_max"])

    max_w = max(edges.values())
    rows = []
    for (src, dst), weight in sorted(edges.items(), key=lambda item: item[1], reverse=True):
        rows.append(
            {
                "from": src,
                "to": dst,
                "avg_rop_kmol_m3_s": weight,
                "ppbv_h": float(rop_to_ppbv_h(weight)),
                "frac_of_max": weight / max_w,
            }
        )
    return pd.DataFrame(rows)


def compute_visible_edges_from_rate_table(
    rate_table: pd.DataFrame,
    node_set: list[str] | tuple[str, ...] = CORE_SPECIES,
    time_window_h: tuple[float, float] | None = DEFAULT_TIME_WINDOW_H,
) -> pd.DataFrame:
    """Aggregate visible core-to-core edges from recorded reaction-rate time series."""
    rate_window = _slice_time_window(rate_table, time_window_h)
    nodes = frozenset(node_set)
    edges: dict[tuple[str, str], float] = {}
    time_s = rate_window["time"]

    for _, equation, col in _iter_rate_columns(rate_window):
        reactants, products = parse_equation(equation)
        avg_ppbv_h = float(_rop_molec_cm3_s_to_ppbv_h(_time_average(rate_window[col], time_s)))
        if avg_ppbv_h == 0:
            continue
        if avg_ppbv_h > 0:
            sources = [sp for sp in reactants if sp in nodes]
            targets = [sp for sp in products if sp in nodes]
        else:
            sources = [sp for sp in products if sp in nodes]
            targets = [sp for sp in reactants if sp in nodes]
        for src in sources:
            for dst in targets:
                if src == dst:
                    continue
                key = (src, dst)
                edges[key] = edges.get(key, 0.0) + abs(avg_ppbv_h)

    if not edges:
        return pd.DataFrame(columns=["from", "to", "avg_rop_kmol_m3_s", "ppbv_h", "frac_of_max"])

    max_w = max(edges.values())
    rows = []
    for (src, dst), ppbv_h in sorted(edges.items(), key=lambda item: item[1], reverse=True):
        rows.append(
            {
                "from": src,
                "to": dst,
                "avg_rop_kmol_m3_s": float(_ppbv_h_to_rop_kmol_m3_s(ppbv_h)),
                "ppbv_h": ppbv_h,
                "frac_of_max": ppbv_h / max_w,
            }
        )
    return pd.DataFrame(rows)


def ordered_edges(df: pd.DataFrame) -> pd.DataFrame:
    order = {edge: i for i, edge in enumerate(EDGE_ORDER)}
    n_ordered = len(order)
    ranked = df.assign(
        _order=[
            order.get((str(row["from"]), str(row["to"])), n_ordered + i)
            for i, row in df.iterrows()
        ]
    )
    return ranked.sort_values("_order", kind="stable").drop(columns="_order")


def _html_label(sp: str, budget: pd.Series) -> str:
    residual = float(budget["residual_abs_ppbv_h"])
    tolerance = float(budget["budget_tolerance_ppbv_h"])
    mark = "closed" if residual < tolerance else "flag"
    return (
        'label=<'
        '<TABLE BORDER="0" CELLBORDER="0" CELLPADDING="1">'
        f'<TR><TD><B>{html.escape(sp)}</B></TD></TR>'
        f'<TR><TD><FONT POINT-SIZE="9">P {budget["production_ppbv_h"]:.2g} / L {budget["loss_ppbv_h"]:.2g}</FONT></TD></TR>'
        f'<TR><TD><FONT POINT-SIZE="9">Net {budget["net_ppbv_h"]:.2g}</FONT></TD></TR>'
        f'<TR><TD><FONT POINT-SIZE="8">{mark}</FONT></TD></TR>'
        "</TABLE>>"
    )


def build_dot_source(edges: pd.DataFrame, budgets: pd.DataFrame) -> str:
    edges = ordered_edges(edges)
    budget_by_species = budgets.set_index("species")
    nodes = sorted(set(CORE_SPECIES).union(edges["from"]).union(edges["to"]))
    weights = edges["avg_rop_kmol_m3_s"].to_numpy(dtype=float)
    if len(weights):
        log_w = np.log10(weights)
        log_min = float(log_w.min())
        log_max = float(log_w.max())
        span = log_max - log_min if log_max > log_min else 1.0
    else:
        log_min = 0.0
        span = 1.0

    lines = [
        "digraph budget {",
        "  rankdir=LR;",
        "  graph [bgcolor=\"white\", pad=\"0.18\"];",
        '  node [shape=ellipse, style=filled, fontname="Helvetica", fontsize=13, color="#272727", penwidth=1.0];',
        '  edge [fontname="Helvetica", fontsize=12, color="#272727", fontcolor="#272727"];',
    ]

    emitted = set()
    for rank in RANKS:
        members = [sp for sp in rank if sp in nodes]
        if members:
            emitted.update(members)
            lines.append("  { rank=same; " + " ".join(f'"{sp}"' for sp in members) + "; }")
    unranked = sorted(set(nodes).difference(emitted))
    if unranked:
        lines.append("  { rank=same; " + " ".join(f'"{sp}"' for sp in unranked) + "; }")

    for sp in nodes:
        color = FAMILY_COLORS.get(_node_family(sp), "#dddddd")
        font_color = _font_color(color)
        pen_color = "#B64342" if budget_by_species.loc[sp, "budget_status"] == "flagged" else "#272727"
        pen_width = "2.2" if pen_color == "#B64342" else "1.0"
        lines.append(
            f'  "{sp}" [{_html_label(sp, budget_by_species.loc[sp])}, '
            f'fillcolor="{color}", fontcolor="{font_color}", color="{pen_color}", penwidth={pen_width}];'
        )

    for row in edges.to_dict("records"):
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


def _format_time_window(time_window_h: tuple[float, float] | None) -> str:
    if time_window_h is None:
        return "full saved interval"
    start_h, end_h = time_window_h
    return f"{start_h:g}-{end_h:g} h"


def _inset_svg(
    svg_text: str,
    n_closed: int,
    n_flagged: int,
    budget_source: str,
    time_window_h: tuple[float, float] | None,
) -> str:
    width, height = _extract_svg_size(svg_text)
    box_w, box_h = 430.0, 98.0
    x0 = max(8.0, width - box_w - 8.0)
    y0 = max(8.0, height - box_h - 8.0)

    lines = [
        '<g id="budget_inset">',
        f'<rect x="{x0:.1f}" y="{y0:.1f}" width="{box_w:.1f}" height="{box_h:.1f}" '
        'rx="3" ry="3" fill="#FFFFFF" fill-opacity="0.94" stroke="#767676" stroke-width="0.8"/>',
        _svg_text(x0 + 10, y0 + 17, "Key", size=12, weight="bold"),
        _svg_text(x0 + 112, y0 + 17, "Budget audit", size=12, weight="bold"),
    ]
    swatches = [
        ("isoprene", "C5H8"),
        ("product", "adduct"),
        ("ro2", "RO2"),
        ("isopooh", "ISOPOOH"),
        ("iepox", "IEPOX"),
    ]
    for i, (family, label) in enumerate(swatches):
        sx = x0 + 10
        sy = y0 + 27 + i * 11
        lines.append(
            f'<rect x="{sx:.1f}" y="{sy:.1f}" width="8" height="8" '
            f'fill="{FAMILY_COLORS[family]}" stroke="#767676" stroke-width="0.4"/>'
        )
        lines.append(_svg_text(sx + 12, sy + 8.0, label, size=11))

    source_text = (
        "Node budget: all_reaction_rates.csv"
        if budget_source == "all_reaction_rates"
        else "Node budget: replayed avg_rop.csv"
    )
    audit_lines = [
        f"{source_text}; window: {_format_time_window(time_window_h)}",
        "Visible edge labels: ppbv h^-1",
        f"Closed: |Residual| < tolerance ({n_closed}); flagged: {n_flagged}",
        "Node text: P/L and Net in ppbv h^-1",
    ]
    y = y0 + 35
    for line in audit_lines:
        lines.append(_svg_text(x0 + 112, y, line, size=11))
        y += 15
    lines.append("</g>")
    return svg_text.replace("</svg>", "\n" + "\n".join(lines) + "\n</svg>")


def render_dot(
    dot_source: str,
    budgets: pd.DataFrame,
    out_dir: str | Path,
    stem: str = "fig6_budget",
    time_window_h: tuple[float, float] | None = DEFAULT_TIME_WINDOW_H,
):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    dot_path = out / f"{stem}.dot"
    dot_path.write_text(dot_source)
    if shutil.which("dot") is None:
        raise RuntimeError("Graphviz 'dot' executable not found")
    svg_path = out / f"{stem}.svg"
    subprocess.run(["dot", "-Tsvg", str(dot_path), "-o", str(svg_path)], check=True)
    counts = budgets["budget_status"].value_counts()
    svg_path.write_text(
        _inset_svg(
            svg_path.read_text(),
            n_closed=int(counts.get("closed", 0)),
            n_flagged=int(counts.get("flagged", 0)),
            budget_source=str(budgets["budget_source"].iloc[0]) if "budget_source" in budgets else "unknown",
            time_window_h=time_window_h,
        )
    )
    if shutil.which("rsvg-convert") is None:
        raise RuntimeError("rsvg-convert executable not found")
    subprocess.run(
        ["rsvg-convert", "-f", "png", "-z", "4", "-o", str(out / f"{stem}.png"), str(svg_path)],
        check=True,
    )
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(out / f"{stem}.pdf"), str(svg_path)], check=True)
    return dot_path


def load_inputs(
    avg_rop_csv: str | Path = AVG_ROP_CSV,
    concentrations_csv: str | Path = CONCENTRATIONS_CSV,
    all_reaction_rates_csv: str | Path = ALL_REACTION_RATES_CSV,
):
    avg_rop = pd.read_csv(avg_rop_csv)
    concentrations = pd.read_csv(concentrations_csv)
    avg_rop["avg_rop_kmol_m3_s"] = pd.to_numeric(avg_rop["avg_rop_kmol_m3_s"], errors="raise")
    all_reaction_rates = None
    if Path(all_reaction_rates_csv).is_file():
        all_reaction_rates = pd.read_csv(all_reaction_rates_csv)
    return avg_rop, concentrations, all_reaction_rates


def make(
    out_dir: str | Path | None = None,
    source_data_csv: str | Path = SOURCE_DATA_CSV,
    time_window_h: tuple[float, float] | None = DEFAULT_TIME_WINDOW_H,
):
    out_dir = out_dir or (data_io.OUT / "images")
    avg_rop, concentrations, all_reaction_rates = load_inputs()
    budgets = compute_preferred_species_budgets(avg_rop, concentrations, all_reaction_rates, time_window_h=time_window_h)
    if all_reaction_rates is not None:
        edges = compute_visible_edges_from_rate_table(all_reaction_rates, time_window_h=time_window_h)
    else:
        edges = compute_visible_edges(avg_rop)
    Path(source_data_csv).parent.mkdir(parents=True, exist_ok=True)
    budgets.to_csv(source_data_csv, index=False)
    dot_path = render_dot(build_dot_source(edges, budgets), budgets, out_dir, time_window_h=time_window_h)

    flagged = budgets[budgets["budget_status"] == "flagged"]
    if flagged.empty:
        print("fig6_budget budget check: all core species closed")
    else:
        print("fig6_budget budget check: flagged species")
        cols = ["species", "production_ppbv_h", "loss_ppbv_h", "trend_ppbv_h", "residual_ppbv_h"]
        print(flagged[cols].to_string(index=False))
    print(f"fig6_budget ({_format_time_window(time_window_h)}) -> {dot_path.parent}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out-dir",
        default=str(data_io.OUT / "images"),
        help="Directory for fig6_budget.{svg,png,pdf,dot}",
    )
    parser.add_argument(
        "--source-data",
        default=str(SOURCE_DATA_CSV),
        help="CSV path for exported species budget source data",
    )
    args = parser.parse_args()
    make(out_dir=args.out_dir, source_data_csv=args.source_data)


if __name__ == "__main__":
    main()
