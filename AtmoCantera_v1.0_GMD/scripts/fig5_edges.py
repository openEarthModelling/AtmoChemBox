"""The edges of Figure 5 from the rate table of a run; fig5.py draws them.

A run records the net rate of progress of every reaction in
all_reaction_rates.csv (molec cm-3 s-1, one column ROP_Rxn_<i>_<equation> per
reaction).
"""
from __future__ import annotations

import re

import numpy as np
import pandas as pd

REPLAY_T = 298.15
REPLAY_P = 101325.0
M_AIR = 2.461e19
R_GAS = 8.314462618
DEFAULT_TIME_WINDOW_H = (0.0, 6.0)
TOKEN_RE = re.compile(r"^(?:(?P<coef>\d+(?:\.\d+)?)\s*)?(?P<species>[A-Za-z][A-Za-z0-9_]*)$")
ROP_COLUMN_RE = re.compile(r"^ROP_Rxn_(?P<index>\d+)_(?P<equation>.+)$")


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


def compute_visible_edges_from_rate_table(
    rate_table: pd.DataFrame,
    node_set: tuple[str, ...],
    time_window_h: tuple[float, float] = DEFAULT_TIME_WINDOW_H,
) -> pd.DataFrame:
    """Edges between the species of ``node_set``, in ppbv h-1, from a rate table.

    For every reaction the recorded net rate of progress is averaged over the
    time window. A positive mean gives an edge from each core reactant to each
    core product, a negative one the other way round. Edges are summed over the
    reactions and listed by decreasing ppbv_h.
    """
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
