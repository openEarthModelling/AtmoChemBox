#!/usr/bin/env python3
"""Verify §4.1 analytical results against simulation steady states.

Self-consistent: reads the actual [O2]/M from each run's output so the
analytical formulas match whatever number density the simulator produced.
"""
import numpy as np
import pandas as pd
from pathlib import Path

HERE = Path(__file__).resolve().parent

# --- Rate constants (T=270 K, CGS) from small_strato.eqn ---
k1 = 2.643e-10   # O2 + hv -> 2O          (SUN^3)
k2 = 8.018e-17   # O + O2 -> O3
k3 = 6.120e-4    # O3 + hv -> O + O2      (SUN)
k4 = 1.576e-15   # O + O3 -> 2O2
k8 = 6.062e-15   # NO + O3 -> NO2 + O2
k9 = 1.069e-11   # NO2 + O -> NO + O2
k10 = 1.289e-2   # NO2 + hv -> NO + O     (SUN)

SUN = 1.0


def steady_tail(series, frac=0.1):
    """Mean of the last `frac` of a time series (steady-state estimate)."""
    n = max(1, int(len(series) * frac))
    return float(np.mean(series.iloc[-n:]))


def main():
    print("=" * 64)
    print("§4.1 Analytical verification")
    print("=" * 64)

    # --- Run-1: pure Chapman, constant SUN ---
    df1 = pd.read_csv(HERE / "out_run1_constant_chapman" / "all_species_concentrations.csv")
    O2_actual = steady_tail(df1["O2"])
    O3_sim = steady_tail(df1["O3"])
    O3_ss_formula = SUN * np.sqrt(k1 * k2 * O2_actual**2 / (k3 * k4))
    rel1 = abs(O3_sim - O3_ss_formula) / O3_ss_formula
    print(f"\n[Run-1] Pure Chapman, constant SUN=1")
    print(f"  [O2] (actual, steady) = {O2_actual:.4e} molec/cm3")
    print(f"  [O3]_ss  sim          = {O3_sim:.4e} molec/cm3")
    print(f"  [O3]_ss  formula      = {O3_ss_formula:.4e} molec/cm3")
    print(f"  relative error        = {rel1:.3e}")
    assert rel1 < 0.05, f"Chapman SS mismatch > 5%: {rel1}"
    print("  PASS (< 5%)")

    # --- Run-2: full mechanism, constant SUN (Leighton ratio) ---
    df2 = pd.read_csv(HERE / "out_run2_constant_full" / "all_species_concentrations.csv")
    O3 = steady_tail(df2["O3"]); O = steady_tail(df2["O"])
    NO = steady_tail(df2["NO"]); NO2 = steady_tail(df2["NO2"])
    ratio_sim = NO2 / NO
    ratio_formula = k8 * O3 / (k9 * O + k10 * SUN)
    rel2 = abs(ratio_sim - ratio_formula) / ratio_formula
    print(f"\n[Run-2] Full mechanism, constant SUN=1")
    print(f"  [NO2]/[NO]  sim     = {ratio_sim:.4e}")
    print(f"  [NO2]/[NO]  formula = {ratio_formula:.4e}")
    print(f"  relative error      = {rel2:.3e}")
    assert rel2 < 0.05, f"Leighton ratio mismatch > 5%: {rel2}"
    print("  PASS (< 5%)")

    print("\nAll analytical checks PASSED.")


if __name__ == "__main__":
    main()
