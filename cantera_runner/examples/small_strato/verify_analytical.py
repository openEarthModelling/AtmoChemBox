#!/usr/bin/env python3
"""Check the Chapman + NOx simulations against the analytical relations.

Reads the three runs written by ../configs/*.yaml (and the ensemble of
run_chapman_ensemble.py) under ../output/ and compares them with

- the pure-Chapman steady state (Sect. 3.2.1, Fig. 3a)
- the Leighton relationship at steady state under constant SUN
- the instantaneous Leighton relationship under diurnal forcing
  (Sect. 3.2.2, Fig. 3b), for daytime points only (SUN >= 0.1)

Exit code is non-zero when a tolerance is violated.

Usage (from the repository root):
    python -m cantera_runner.examples.small_strato.verify_analytical
"""
import numpy as np
import pandas as pd
from pathlib import Path

from cantera_runner.examples.small_strato.analytical import chapman_o3_ss, leighton_ratio

HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "output"
SUN = 1.0                 # constant-photolysis runs
DAYTIME_SUN_MIN = 0.1     # Leighton statistics exclude the night


def steady_tail(series, frac=0.1):
    """Mean of the last `frac` of a time series (steady-state estimate)."""
    n = max(1, int(len(series) * frac))
    return float(np.mean(series.iloc[-n:]))


def check_chapman_steady_state():
    """Fig. 3a: every ensemble member ends at the analytical [O3]_ss."""
    ens = pd.read_csv(OUTPUT / "chapman_ensemble" / "chapman_ensemble.csv")
    runs = [c for c in ens.columns if c.startswith("run_")]
    O3_ss = float(ens["O3_ss"].iloc[0])
    rel = np.abs(ens[runs].iloc[-1].values - O3_ss) / O3_ss
    print(f"[1] Pure Chapman, constant SUN, {len(runs)} initial [O3]: "
          f"[O3]_ss = {O3_ss:.4e} molec/cm3")
    print(f"    terminal relative error: max {100*rel.max():.3f}%, "
          f"median {100*np.median(rel):.3f}%")
    assert rel.max() < 0.01, f"Chapman steady state not reached: {rel.max():.3e}"

    # Single run (configs/chapman_constant.yaml): compare with the formula
    # evaluated at the simulated [O2].
    df = pd.read_csv(OUTPUT / "chapman_constant" / "all_species_concentrations.csv")
    O2_actual, O3_sim = steady_tail(df["O2"]), steady_tail(df["O3"])
    O3_formula = float(chapman_o3_ss(O2_actual, sun=SUN))
    rel1 = abs(O3_sim - O3_formula) / O3_formula
    print(f"    single run: [O2] = {O2_actual:.4e}, [O3] sim = {O3_sim:.4e}, "
          f"formula = {O3_formula:.4e}, error = {100*rel1:.3f}%")
    assert rel1 < 0.05, f"Chapman SS mismatch > 5%: {rel1}"


def check_leighton_steady_state():
    """Constant SUN, full mechanism: steady-state [NO2]/[NO] equals the Leighton ratio."""
    df = pd.read_csv(OUTPUT / "full_constant" / "all_species_concentrations.csv")
    O3, O, NO, NO2 = (steady_tail(df[c]) for c in ("O3", "O", "NO", "NO2"))
    ratio_sim = NO2 / NO
    ratio_formula = float(leighton_ratio(O3, O, SUN))
    rel = abs(ratio_sim - ratio_formula) / ratio_formula
    print(f"[2] Full mechanism, constant SUN, steady state: "
          f"[NO2]/[NO] sim = {ratio_sim:.5e}, Leighton = {ratio_formula:.5e}, "
          f"error = {100*rel:.3e}%")
    assert rel < 0.05, f"Leighton ratio mismatch > 5%: {rel}"


def check_leighton_diurnal():
    """Diurnal forcing: simulated [NO]/[NO2] against the inverted Leighton ratio."""
    sp = pd.read_csv(OUTPUT / "full_diurnal" / "all_species_concentrations.csv")
    ev = pd.read_csv(OUTPUT / "full_diurnal" / "environment_variables.csv")
    sim = (sp["NO"] / sp["NO2"]).values                      # plotted quantity
    formula = 1.0 / leighton_ratio(sp["O3"].values, sp["O"].values, ev["sun"].values)
    rel = np.abs(sim - formula) / formula
    print("[3] Full mechanism, diurnal forcing: [NO]/[NO2] vs inverted Leighton ratio")
    for lo, hi, label in ((0.1, 1.01, "daytime, SUN >= 0.1"),
                          (0.1, 0.3, "dawn/dusk, 0.1 <= SUN < 0.3"),
                          (0.5, 1.01, "SUN >= 0.5"),
                          (0.9, 1.01, "near noon, SUN >= 0.9")):
        m = (ev["sun"].values >= lo) & (ev["sun"].values < hi)
        print(f"    {label:28s} n = {int(m.sum()):5d}: mean {100*rel[m].mean():6.2f}%, "
              f"median {100*np.median(rel[m]):6.2f}%, max {100*rel[m].max():6.2f}%")
        if label.startswith("near noon"):
            noon_max = rel[m].max()
    assert noon_max < 0.01, f"near-noon Leighton deviation too large: {noon_max:.3e}"


def main():
    print("=" * 72)
    print("Chapman + NOx verification against analytical relations")
    print("=" * 72)
    check_chapman_steady_state()
    print()
    check_leighton_steady_state()
    print()
    check_leighton_diurnal()
    print("\nAll analytical checks PASSED.")


if __name__ == "__main__":
    main()
