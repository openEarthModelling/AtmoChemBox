#!/usr/bin/env python
"""Batch8 shift audit: new (AIR-dereference) box outputs vs the Batch7 baseline.

The user-confirmed gate: any per-mechanism O3/OH/HO2 shift larger than 5%
must be ATTRIBUTED before the Batch8 commit. Pre-registered expected shifts:

  * carrier rows folded by X_INIT fraction: 0.20946/0.209 vs 0.21/0.209 —
    ~0.2-0.5% on rows whose fold was recovered from the standard fraction;
  * total-bath Troe/EP3 rows (the old converter folded [AIR] into k while the
    integrator ALSO multiplied mass action): the dereference removes the
    double count — a CORRECTION of the +22% latent error class, direction
    and size mechanism-dependent;
  * racm O3-formation: the 4.773x upstream anomaly documented in §8 Batch4
    (source A already carries 1/0.20946).

The baseline is a full rerun of the Batch7 code in the worktree
/tmp/batch8-baseline (same driver-era YAMLs and wrf_box.jl, AIR X_INIT).
Compare per mechanism at t=24h (frozen) and t=96h end (diurnal).
"""

import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
NEW = os.path.join(HERE, "..", "julia", "output")
OLD = sys.argv[1] if len(sys.argv) > 1 else "/tmp/batch8-baseline/julia/output"
CONCEPTS = ["O3", "OH", "HO2", "NO", "NO2"]
GATE = 0.05


def load_columns(path):
    with open(path) as f:
        rows = list(csv.reader(f))
    return {n.lower(): [float(r[i]) for r in rows[1:]]
            for i, n in enumerate(rows[0]) if n}, \
           [float(r[0]) / 3600.0 for r in rows[1:]]


def at_time(t, hours):
    best, bi = abs(t[0] - hours), 0
    for i, h in enumerate(t):
        if abs(h - hours) < best:
            best, bi = abs(h - hours), i
    return bi


def crosswalk():
    path = os.path.join(HERE, "..", "julia", "species_crosswalk.csv")
    with open(path) as f:
        return {(m, c): s.lower() for c, m, s in csv.reader(f) if c != "concept"}


def ratio(new_v, old_v):
    if old_v <= 0.0 and new_v <= 0.0:
        return 1.0, "both zero"
    if old_v <= 0.0:
        return math.inf, "baseline zero"
    return new_v / old_v, ""


def main():
    xw = crosswalk()
    # Canonical 30 = the committed YAMLs, not whatever lives in output/ (stale
    # Batch5 sensitivity-variant dirs like *_mozinit/_perturb would otherwise
    # surface as "missing run").
    yaml_dir = os.path.join(HERE, "..", "julia", "mechanisms")
    mechs = sorted(f[:-5] for f in os.listdir(yaml_dir) if f.endswith(".yaml"))
    flagged = []
    print(f"{'mech':<28}{'mode':<9}{'concept':<7}{'t=24h':>9}{'end':>9}  flag")
    for mech in mechs:
        for mode, fname, tend in (("frozen", "box_states.csv", 24.0),
                                  ("diurnal", "box_states_diurnal.csv", 96.0)):
            new_p = os.path.join(NEW, mech, fname)
            old_p = os.path.join(OLD, mech, fname)
            if not (os.path.isfile(new_p) and os.path.isfile(old_p)):
                print(f"{mech:<28}{mode:<9}-- missing run --")
                continue
            new_d, new_t = load_columns(new_p)
            old_d, _ = load_columns(old_p)
            i24 = at_time(new_t, 24.0)
            iend = at_time(new_t, tend)
            for c in CONCEPTS:
                tok = xw.get((mech, c))
                if tok is None or tok not in new_d or tok not in old_d:
                    print(f"{mech:<28}{mode:<9}{c:<7}{'--':>9}{'--':>9}  no column")
                    continue
                r24, _ = ratio(new_d[tok][i24], old_d[tok][i24])
                re_, _ = ratio(new_d[tok][iend], old_d[tok][iend])
                # Night-endpoint trace guard: NO collapses to ~1e-27 mol/m³
                # (1e-10 cm⁻³, solver noise around zero) after sunset — ratios
                # of numerical zero are meaningless (159x, inf, 0.004...).
                trace = (abs(old_d[tok][iend]) * 6.02214076e17 < 1e5
                         and abs(new_d[tok][iend]) * 6.02214076e17 < 1e5)
                mark = " trace" if trace else ""
                if not trace:
                    if (abs(r24 - 1.0) > GATE if math.isfinite(r24) else True) or \
                       (abs(re_ - 1.0) > GATE if math.isfinite(re_) else True):
                        mark = " >5%"
                        flagged.append((mech, mode, c, r24, re_))
                print(f"{mech:<28}{mode:<9}{c:<7}{r24:>9.3f}{re_:>9.3f}{mark}")
    print(f"\n{len(flagged)} of {len(mechs) * 2 * len(CONCEPTS)} comparisons "
          f"outside the ±{GATE:.0%} gate — each needs attribution before commit")


if __name__ == "__main__":
    main()
