#!/usr/bin/env python
"""Zero-perturbation regression: het freeze in `zero` mode vs the gas-only
freeze, both 4-day diurnal runs.  The het run's 115 het rows (62
gc-het-uptake + 6 K_MT gc-het-sulfate-seasalt + 41 gc-het-halide-uptake +
6 gc-het-aqueous K_CLD) lower through symbolic_rate with every minted
parameter at its default 0 — the rates are structurally zero (the halide
rows too: γ templates at default-0 composition give γ=0, gates 0; the
K_CLD rows: default LWC=0 fails the SET_SO2 entry gate, the whole chain
resolves to nothing) — so the two CSVs must agree to solver tolerance.

Usage: python scripts/cmp_zero_perturbation.py [het_csv] [gas_csv]
"""

import csv
import sys

HERE_DEF = "julia_runner/output/data"

het_csv = sys.argv[1] if len(sys.argv) > 1 else \
    f"{HERE_DEF}/geoschem_fullchem_het/box_states_diurnal.csv"
gas_csv = sys.argv[2] if len(sys.argv) > 2 else \
    f"{HERE_DEF}/geoschem_fullchem_tuvx/box_states_diurnal.csv"

KEY = ["O3", "NO", "NO2", "OH", "HO2", "ISOP", "CH2O", "H2O2", "HNO3",
       "N2O5", "NO3", "SO2", "HCl", "ClNO2", "HBr", "BrNO3", "HOBr",
       "HOCl", "BrCl", "HNO2", "SO4", "HMS", "PSO4AQ"]


def load(path):
    with open(path, newline="") as fh:
        rd = csv.reader(fh)
        names = next(rd)[1:]
        rows = [(float(r[0]), [float(v) for v in r[1:]]) for r in rd]
    return names, rows


hn, hr = load(het_csv)
gn, gr = load(gas_csv)
assert hr[0][0] == gr[0][0] and hr[-1][0] == gr[-1][0], "time grids differ"
if len(hr) != len(gr):
    print(f"[warn] row counts differ ({len(hr)} vs {len(gr)}); comparing "
          f"the common prefix")

hidx = {n: i for i, n in enumerate(hn)}
gidx = {n: i for i, n in enumerate(gn)}
shared = [k for k in KEY if k in hidx and k in gidx]
worst = {k: 0.0 for k in shared}
FLOOR = 1.66e-12      # mol/m³ ≈ 1e6 molec/cm³ — same noise floor as the
                     # wiring testset: a species consumed below this has no
                     # meaningful relative comparison (underflow tail)
for (t_h, vh), (t_g, vg) in zip(hr, gr):
    for k in shared:
        a, b = vh[hidx[k]], vg[gidx[k]]
        denom = max(abs(a), abs(b), FLOOR)
        worst[k] = max(worst[k], abs(a - b) / denom)

print(f"{'species':8s} worst rel diff")
overall = 0.0
for k in shared:
    print(f"{k:8s} {worst[k]:.3e}")
    overall = max(overall, worst[k])
print(f"\nOVERALL {overall:.3e} over {len(shared)} key species, "
      f"{min(len(hr), len(gr))} shared save points")
sys.exit(0 if overall < 1.0e-3 else 1)
