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
    # gen 1: OH-adducts (→ RO2 via +O2) and the two direct RO2 channels
    "CISOPA", "TISOPA", "CISOPC", "TISOPC", "NISOPO2", "ISOP34O2",
    # gen 2: main β-hydroxy peroxy radicals
    "ISOPAO2", "ISOPBO2", "ISOPCO2", "ISOPDO2",
    # gen 3: first-generation products (ISOPOOH, HPALD)
    "ISOPAOOH", "ISOPBOOH", "ISOPCOOH", "ISOPDOOH", "NISOPOOH", "ISOP34OOH",
    "C5HPALD1", "C5HPALD2",
    # gen 4: epoxides
    "IEPOXA", "IEPOXB", "IEPOXC", "HIEPOXB",
]

EXTENDED_NODES = CORE_NODES + [
    # gen 2 cis/trans RO2
    "CISOPAO2", "CISOPCO2",
    # gen 3 organic nitrates (RO2 + NO channel)
    "ISOPANO3", "ISOPBNO3", "ISOPCNO3", "ISOPDNO3", "NISOPNO3", "ISOP34NO3",
    # gen 3 C4 unsaturated carbonyls (RO2 fragmentation)
    "MACR", "MVK",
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


def compute_generations(edges, root="C5H8"):
    """Shortest-path BFS depth from root over the edge DAG.

    Used for hierarchical left-to-right layout: each degradation generation
    becomes one rank=same column. Nodes unreachable from root are omitted
    (the caller drops or floats them).
    """
    from collections import deque
    children = {}
    node_set = set()
    for (a, b) in edges:
        children.setdefault(a, set()).add(b)
        node_set.add(a)
        node_set.add(b)
    gen = {}
    if root in node_set:
        gen[root] = 0
        q = deque([root])
        while q:
            s = q.popleft()
            for c in children.get(s, ()):
                if c not in gen:
                    gen[c] = gen[s] + 1
                    q.append(c)
    return gen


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


def build_dot_source(edges, node_set, generations, top_labels=20,
                     threshold_pct=0.0, T=REPLAY_T, P=REPLAY_P):
    """Build a Graphviz DOT source string from edges (pure, no binary needed).

    rankdir=LR with rank=same groups per topological generation (from
    `generations`); family fill colors; edge penwidth ~ log10(weight); top
    edges labeled in ppbv/h.
    """
    import numpy as np
    edges = threshold_edges(edges, threshold_pct)
    lines = [
        "digraph flux {",
        "  rankdir=LR;",
        '  node [shape=ellipse, style=filled, fontname="Helvetica"];',
        '  edge [fontname="Helvetica"];',
    ]
    # generation rank groups from topological BFS (nodes absent from
    # `generations` get no rank group and float freely)
    by_gen = {}
    for sp in sorted(node_set):
        g = generations.get(sp)
        by_gen.setdefault(g, []).append(sp)
    for gen, members in sorted(by_gen.items(), key=lambda kv: (kv[0] is None, kv[0])):
        if gen is None:
            continue
        lines.append("  { rank=same; " + " ".join(f'"{m}"' for m in members) + "; }")
    # nodes
    for sp in sorted(node_set):
        color = FAMILY_COLORS.get(_node_family(sp), "#dddddd")
        lines.append(f'  "{sp}" [fillcolor="{color}"];')
    # edges
    if edges:
        weights = np.array(list(edges.values()), dtype=float)
        log_w = np.log10(weights)
        log_min, log_max = float(log_w.min()), float(log_w.max())
        span = (log_max - log_min) if log_max > log_min else 1.0
        ranked = sorted(edges.items(), key=lambda kv: kv[1], reverse=True)
        labeled = {k for k, _ in ranked[:top_labels]}
        for (src, dst), w in edges.items():
            t = (np.log10(w) - log_min) / span if span > 0 else 1.0
            penwidth = 0.5 + 3.0 * float(t)
            attrs = [f"penwidth={penwidth:.2f}"]
            if (src, dst) in labeled:
                _, ppbv_h = convert_units(np.array([w]), T, P)
                attrs.append(f'label="{ppbv_h[0]:.2g} ppbv/h"')
            lines.append(f'  "{src}" -> "{dst}" [{", ".join(attrs)}];')
    lines.append("}")
    return "\n".join(lines) + "\n"


def write_edge_list(edges, path, T=REPLAY_T, P=REPLAY_P):
    """Write edge_list.csv ranked by weight, with unit conversions."""
    import numpy as np
    max_w = max(edges.values()) if edges else 1.0
    rows = []
    for (src, dst), w in sorted(edges.items(), key=lambda kv: kv[1], reverse=True):
        molec, ppbv_h = convert_units(np.array([w]), T, P)
        rows.append({
            "from": src, "to": dst,
            "avg_rop_kmol_m3_s": w,
            "molec_cm3_s": molec[0],
            "ppbv_h": ppbv_h[0],
            "frac_of_max": w / max_w,
        })
    fieldnames = ["from", "to", "avg_rop_kmol_m3_s", "molec_cm3_s", "ppbv_h", "frac_of_max"]
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def write_top_edges(edges, path, top_n=20, T=REPLAY_T, P=REPLAY_P):
    """Write a human-readable ranked top-N pathway list (ppbv/h)."""
    import numpy as np
    ranked = sorted(edges.items(), key=lambda kv: kv[1], reverse=True)[:top_n]
    lines = [
        f"# Top {len(ranked)} pathways by avg forward ROP",
        f"# Units: ppbv/h (T={T:.2f} K, P={P:.0f} Pa)",
        "",
    ]
    for i, ((src, dst), w) in enumerate(ranked, 1):
        _, ppbv_h = convert_units(np.array([w]), T, P)
        lines.append(f"{i:3d}. {src} -> {dst}   {ppbv_h[0]:.3e} ppbv/h"
                     f"   ({w:.3e} kmol/m^3/s)")
    Path(path).write_text("\n".join(lines) + "\n")


# ---- Integration functions (lazy Cantera import) ---------------------------


def load_mechanism(mech_path):
    """Load the chamber YAML as a ct.Solution with custom rates registered."""
    import sys
    import cantera as ct
    src_dir = Path(__file__).resolve().parent
    repos_dir = src_dir.parents[3]                       # .../REPOS
    converter_dir = repos_dir / "kpp-cantera-converter_geoschem"
    cantera_sim_dir = repos_dir / "cantera-simulator"
    sys.path.insert(0, str(converter_dir))
    import custom_rates.generic as _cr_converter  # noqa: F401
    sys.path.pop(0)
    sys.path.insert(0, str(cantera_sim_dir))
    import custom_rates.generic  # noqa: F401
    return ct.Solution(str(mech_path))


def _meta_from_gas(gas):
    return [
        {
            "index": k,
            "equation": gas.reaction(k).equation,
            "reactants": dict(gas.reaction(k).reactants),
            "products": dict(gas.reaction(k).products),
        }
        for k in range(gas.n_reactions)
    ]


def replay_avg_rop(gas, all_species_csv, cache_path=None, T=REPLAY_T, P=REPLAY_P,
                   progress=False):
    """Time-average forward_rates_of_progress over saved mole fractions.

    Returns (avg_rop ndarray[n_reactions], reaction_meta list). When cache_path
    is given and matches gas.n_reactions, the cached averages are loaded and
    meta is rebuilt from the gas; otherwise the full replay runs and (if
    cache_path given) the averages are cached.
    """
    import numpy as np
    import pandas as pd

    if cache_path is not None and Path(cache_path).exists():
        cached = pd.read_csv(cache_path)
        if len(cached) == gas.n_reactions:
            avg_rop = cached["avg_rop_kmol_m3_s"].to_numpy(dtype=float)
            return avg_rop, _meta_from_gas(gas)

    df = pd.read_csv(all_species_csv)
    species_cols = [c for c in df.columns if c != "time"]
    name_to_idx = {nm: gas.species_index(nm) for nm in species_cols
                   if nm in gas.species_names}
    acc = np.zeros(gas.n_reactions)
    n_steps = 0
    X = np.zeros(gas.n_species)
    for i in range(len(df)):
        X[:] = 0.0
        for nm, idx in name_to_idx.items():
            X[idx] = float(df[nm].iloc[i])
        total = X.sum()
        if total > 0:
            X /= total
        gas.TPX = T, P, X
        acc += gas.forward_rates_of_progress
        n_steps += 1
        if progress and n_steps % 50 == 0:
            print(f"  replay {n_steps}/{len(df)} steps")
    avg_rop = acc / max(n_steps, 1)

    if cache_path is not None:
        meta = _meta_from_gas(gas)
        pd.DataFrame({
            "reaction_index": range(gas.n_reactions),
            "equation": [m["equation"] for m in meta],
            "avg_rop_kmol_m3_s": avg_rop,
        }).to_csv(cache_path, index=False)

    return avg_rop, _meta_from_gas(gas)


def render_dot(dot_source, out_dir, stem):
    """Write stem.dot and render stem.svg + stem.png via the dot binary.

    If the dot binary is unavailable, writes only the .dot and warns (so the
    graph can be rendered later/elsewhere).
    """
    import shutil
    import subprocess
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    dot_path = out_dir / f"{stem}.dot"
    dot_path.write_text(dot_source)
    if shutil.which("dot") is None:
        print(f"  WARNING: graphviz 'dot' not found; wrote {dot_path.name} only.")
        return
    for fmt in ("svg", "png"):
        out_file = out_dir / f"{stem}.{fmt}"
        subprocess.run(["dot", f"-T{fmt}", str(dot_path), "-o", str(out_file)],
                       check=True)


def build_scheme(avg_rop, reaction_meta, node_set, out_dir,
                 threshold_pct=0.0, top_labels=20, root="C5H8"):
    """Build edges + write DOT/SVG/PNG + edge_list + top_edges for one node set.

    Generation ranks come from the FULL edge set (structural connectivity from
    `root`), so the degradation chain stays connected even when the flux
    threshold prunes individual edges. The threshold only controls which edges
    are drawn; edges/nodes not on a path from `root` are dropped so the figure
    shows a single isoprene-degradation chain.
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    reactions = [
        {"reactants": m["reactants"], "products": m["products"],
         "avg_rop": float(avg_rop[k])}
        for k, m in enumerate(reaction_meta)
    ]
    full_edges = build_edges(reactions, node_set)
    generations = compute_generations(full_edges, root=root)
    display_edges = threshold_edges(full_edges, threshold_pct)
    # keep only edges on the reachable degradation chain
    display_edges = {(a, b): w for (a, b), w in display_edges.items()
                     if a in generations and b in generations}
    drawn = set()
    for src, dst in display_edges:
        drawn.add(src)
        drawn.add(dst)
    node_subset = sorted(drawn)
    write_edge_list(display_edges, out_dir / "edge_list.csv")
    write_top_edges(display_edges, out_dir / "top_edges.txt", top_n=top_labels)
    # label every drawn edge so all flux data is visible (no "data-less" nodes)
    dot_source = build_dot_source(display_edges, node_subset, generations,
                                  top_labels=len(display_edges), threshold_pct=0.0)
    render_dot(dot_source, out_dir, "flux_graph")
    print(f"  {out_dir.name}: {len(node_subset)} nodes, {len(display_edges)} edges")


def main():
    import argparse
    parser = argparse.ArgumentParser(
        description="Species reaction-flux graph (time-averaged ROP) for a FIXCIT sim")
    parser.add_argument("--results-dir", required=True,
                        help="Sim results dir (must contain all_species_concentrations.csv)")
    parser.add_argument("--scheme", choices=["core", "extended", "both"], default="both")
    parser.add_argument("--threshold-pct", type=float, default=0.0,
                        help="Drop edges below this %% of max flux (default 0 = show all)")
    parser.add_argument("--top-labels", type=int, default=20)
    parser.add_argument("--replay", action="store_true",
                        help="Force recompute avg ROP (ignore cache)")
    parser.add_argument("--mech", default=str(MECH_PATH))
    args = parser.parse_args()

    results = Path(args.results_dir)
    all_species_csv = results / "all_species_concentrations.csv"
    if not all_species_csv.exists():
        raise FileNotFoundError(
            f"{all_species_csv} not found. Re-run: fixcit_simulate.py --save-all-species")
    rpa_dir = results / "rpa"
    rpa_dir.mkdir(parents=True, exist_ok=True)
    cache = rpa_dir / "avg_rop.csv"
    if args.replay and cache.exists():
        cache.unlink()

    gas = load_mechanism(args.mech)
    print(f"Mechanism: {gas.n_species} species, {gas.n_reactions} reactions")
    avg_rop, meta = replay_avg_rop(gas, all_species_csv, cache_path=cache,
                                   progress=True)
    print(f"Avg ROP ready (cache: {cache})")

    schemes = []
    if args.scheme in ("core", "both"):
        schemes.append(("core", CORE_NODES))
    if args.scheme in ("extended", "both"):
        schemes.append(("extended", EXTENDED_NODES))

    for name, nodes in schemes:
        valid = [sp for sp in nodes if sp in gas.species_names]
        missing = [sp for sp in nodes if sp not in gas.species_names]
        if missing:
            print(f"  WARNING [{name}]: dropped nodes not in mechanism: {missing}")
        build_scheme(avg_rop, meta, valid, rpa_dir / name,
                     threshold_pct=args.threshold_pct, top_labels=args.top_labels)
    print(f"\nDone. Outputs in {rpa_dir}")


if __name__ == "__main__":
    main()
