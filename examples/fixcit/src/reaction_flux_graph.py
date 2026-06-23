#!/usr/bin/env python3
"""Species-level reaction-flux graph for the FIXCIT isoprene simulation.

Builds a directed graph: species nodes, reaction edges, edge weights = the
forward rate of progress time-averaged over the simulation. Cantera exposes
the live mechanism at runtime (reaction.reactants/.products,
forward_rates_of_progress), so the graph is built by querying the mechanism
directly. See
docs/superpowers/specs/2026-06-22-reaction-flux-graph-design.md.

Design: all pure logic (this top section) has NO Cantera/Graphviz import, so
unit tests of build_edges/threshold_edges/convert_units/build_dot_source run
without loading the mechanism. Integration functions below use lazy imports.
"""
from __future__ import annotations

import csv
from pathlib import Path

# ---- Physical constants & replay conditions --------------------------------

AVOGADRO = 6.02214076e23           # molec/mol
R_GAS = 8.314462618                # J/(mol·K)
REPLAY_T = 298.15                  # K  (chamber is temperature-controlled)
REPLAY_P = 101325.0               # Pa

MECH_PATH = (Path(__file__).resolve().parent.parents[1]
             / "mcm" / "mcm_isoprene_ch3ono_chamber.yaml")

# ---- Node sets (verified against the mechanism) ----------------------------

CORE_NODES = [
    "C5H8",
    "ISOPAO2", "ISOPBO2", "ISOPCO2", "ISOPDO2", "NISOPO2",
    "ISOPAOOH", "ISOPBOOH", "ISOPCOOH", "ISOPDOOH", "NISOPOOH",
    "IEPOXA", "IEPOXB", "IEPOXC", "HIEPOXB",
    "C5HPALD1", "C5HPALD2",
    "OH", "HO2", "NO", "NO2", "CH3O2",
    "HCHO",
]

EXTENDED_NODES = CORE_NODES + [
    "CISOPAO2", "CISOPCO2", "TISOPA", "TISOPC", "ISOP34O2", "ISOP34OOH",
    "ISOPANO3", "ISOPBNO3", "ISOPCNO3", "ISOPDNO3", "NISOPNO3", "ISOP34NO3",
    "MACR", "MVK", "MGLYOX", "ACETOL",
    "HCOOH", "CH3CO2H", "CO", "H2O2", "HNO3", "HO2NO2", "CH3OOH",
]

RADICALS = frozenset({"OH", "HO2", "NO", "NO2", "CH3O2"})

FAMILY_COLORS = {
    "isoprene": "#111111",
    "ro2": "#4477aa",
    "isopooh": "#66c2a5",
    "iepox": "#f4a582",
    "hpald": "#fee08b",
    "nitrate": "#c2a5cf",
    "radical": "#d6604d",
    "product": "#bbbbbb",
}


def _node_family(sp: str) -> str:
    """Classify a species into a color family (cosmetic)."""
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


def _node_generation(sp: str):
    """Generation rank for left-to-right layout, or None to float."""
    fam = _node_family(sp)
    if fam == "isoprene":
        return 0
    if fam == "ro2":
        return 1
    if fam in ("isopooh", "iepox", "hpald", "nitrate"):
        return 2
    if fam == "product":
        return 3
    return None  # radicals float


# ---- Edge construction (pure) ----------------------------------------------

def build_edges(reactions, node_set):
    """Build aggregated directed edge weights from reactions.

    For each reaction with avg_rop > 0, draw an edge from every node reactant
    to every node product (summed across parallel reactions). Self-loops and
    reactions lacking a node on either side are skipped. Edge weight is the
    raw forward ROP (kmol/m^3/s), not stoichiometry-weighted.
    """
    nodes = frozenset(node_set)
    edges: dict[tuple[str, str], float] = {}
    for rxn in reactions:
        rop = float(rxn["avg_rop"])
        if rop <= 0:
            continue
        r_nodes = [s for s in rxn["reactants"] if s in nodes]
        p_nodes = [s for s in rxn["products"] if s in nodes]
        for src in r_nodes:
            for dst in p_nodes:
                if src == dst:
                    continue
                key = (src, dst)
                edges[key] = edges.get(key, 0.0) + rop
    return edges


def threshold_edges(edges, threshold_pct):
    """Drop edges whose weight is below threshold_pct% of the max edge weight."""
    if not edges:
        return {}
    max_w = max(edges.values())
    cutoff = max_w * (threshold_pct / 100.0)
    return {k: v for k, v in edges.items() if v >= cutoff}


def time_average(rop_history):
    """Elementwise mean of forward ROP over all timesteps.

    rop_history: array-like, shape (n_timesteps, n_reactions).
    Returns ndarray shape (n_reactions,).
    """
    import numpy as np
    arr = np.asarray(rop_history, dtype=float)
    return arr.mean(axis=0)


def convert_units(avg_rop_kmol_m3_s, T_kelvin, P_pa):
    """Convert avg forward ROP (kmol/m^3/s) to display units.

    Returns (molec/cm^3/s, ppbv/h) as ndarrays the same shape as the input.
    """
    import numpy as np
    r = np.asarray(avg_rop_kmol_m3_s, dtype=float)
    molec_cm3_s = r * (1e3 * AVOGADRO) / 1e6        # r * 6.02214076e20
    C_total_kmol_m3 = P_pa / (R_GAS * T_kelvin) / 1e3  # mol/m^3 -> kmol/m^3
    ppbv_h = r / C_total_kmol_m3 * 1e9 * 3600
    return molec_cm3_s, ppbv_h
