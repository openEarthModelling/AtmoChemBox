#!/usr/bin/env python3
"""Plot ROP diagnostic for FIXCIT simulation debugging.

Visualizes reaction rates of progress (ROP) for key chemical pathways:
1. H2O2 budget (production vs loss)
2. ISOPOOH / CH3OOH production channels
3. RO2 fate competition (HO2 vs NO vs RO2)
4. Radical cycle (HO2, OH sources and sinks)
5. OH budget

Usage:
    python plot_rop.py <sim_dir>
"""

import sys
from pathlib import Path

RUNNER_DIR = Path(__file__).resolve().parents[3]  # = cantera_runner (cantera_sim/custom_rates)
sys.path.insert(0, str(RUNNER_DIR))

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from data_extractor import load_from_wide_csv, get_experiment_bounds_from_csv

M_AIR = 2.461e19  # molec/cm3


# ── Column-name helpers ──────────────────────────────────────────────

def _rop_col(eq: str) -> str:
    """Match the ROP column name from selected_reaction_rates.csv."""
    return "ROP_" + eq.replace(" ", "").replace("=>", "=").replace("<=>", "=")


def _k_col(eq: str) -> str:
    return "k_" + eq.replace(" ", "").replace("=>", "=").replace("<=>", "=")


def _safe_sum(df: pd.DataFrame, cols: list[str]) -> pd.Series:
    """Sum columns, treating missing columns as zero."""
    series = pd.Series(0.0, index=df.index)
    for c in cols:
        if c in df.columns:
            series += df[c]
    return series


# ── Reaction groups ──────────────────────────────────────────────────

# H2O2 formation: 4 channels of HO2+HO2
H2O2_PROD_EQS = [
    "H2O + 2 HO2 + M => H2O + H2O2 + M",
    "2 HO2 + M => H2O2 + M",
    "2 HO2 + H2O => H2O2 + H2O",
    "2 HO2 => H2O2",
]

# H2O2 loss
H2O2_LOSS_EQS = [
    "H2O2 + OH => HO2",
]

# CH3OOH formation (duplicate reaction — only last channel in CSV)
CH3OOH_PROD_EQS = [
    "CH3O2 + HO2 => CH3OOH",
]

# ISOPOOH formation: 5 primary + 2 cis-isomer
ISOPOOH_PROD_EQS = [
    "HO2 + ISOPAO2 => ISOPAOOH",
    "HO2 + ISOPBO2 => ISOPBOOH",
    "HO2 + ISOPCO2 => ISOPCOOH",
    "HO2 + ISOPDO2 => ISOPDOOH",
    "HO2 + NISOPO2 => NISOPOOH",
    "CISOPAO2 + HO2 => ISOPAOOH",
    "CISOPCO2 + HO2 => ISOPCOOH",
]

# Isoprene + OH: all 7 channels
ISOP_OH_EQS = [
    "C5H8 + OH => CISOPA",
    "C5H8 + OH => TISOPA",
    "C5H8 + OH => CISOPC",
    "C5H8 + OH => TISOPC",
    "C5H8 + OH => HO2 + PE4E2CO",
    "C5H8 + OH => HO2 + ME3BU3ECHO",
    "C5H8 + OH => ISOP34O2",
]

# HO2 + NO
HO2_NO_EQ = "HO2 + NO => NO2 + OH"

# CH3ONO photolysis
CH3ONO_PHOTO_EQ = "CH3ONO => HCHO + HO2 + NO"

# RO2 + NO → alkoxy + NO2 (major)
RO2_NO_ALKOXY_EQS = [
    "ISOPAO2 + NO => ISOPAO + NO2",
    "ISOPBO2 + NO => ISOPBO + NO2",
]

# RO2 + NO → organic nitrate (minor)
RO2_NO_NITRATE_EQS = [
    "ISOPAO2 + NO => ISOPANO3",
    "ISOPBO2 + NO => ISOPBNO3",
]


# ── Plotting functions ───────────────────────────────────────────────

def plot_rop_diagnostic(
    rop_df: pd.DataFrame,
    species_df: pd.DataFrame,
    doy_start: float,
    doy_end: float,
    output_path: str,
):
    """Generate 5-panel ROP diagnostic figure."""

    fig, axes = plt.subplots(5, 1, figsize=(14, 18), sharex=True)

    t_hr = rop_df["time"] / 3600.0
    scale = 1e6  # display in 10^6 molec/cm3/s

    # ── Panel 1: H2O2 budget ─────────────────────────────────────
    ax = axes[0]
    h2o2_prod = _safe_sum(rop_df, [_rop_col(eq) for eq in H2O2_PROD_EQS])
    h2o2_loss = _safe_sum(rop_df, [_rop_col(eq) for eq in H2O2_LOSS_EQS])
    h2o2_net = h2o2_prod - h2o2_loss

    ax.plot(t_hr, h2o2_prod / scale, "r-", lw=1.5, label="Production (HO2+HO2)")
    ax.plot(t_hr, h2o2_loss / scale, "b-", lw=1.5, label="Loss (H2O2+OH)")
    ax.plot(t_hr, h2o2_net / scale, "k--", lw=1.0, label="Net")
    ax.set_ylabel("ROP  (10$^6$ molec cm$^{-3}$ s$^{-1}$)", fontsize=9)
    ax.set_title("(a) H$_2$O$_2$ Budget", loc="left", fontsize=10, fontweight="bold")
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(True, linestyle="--", alpha=0.3)
    ax.tick_params(labelsize=8)

    # Annotate individual channel contributions at peak
    peak_idx = h2o2_prod.idxmax()
    print(f"\n=== H2O2 budget at peak production (t={t_hr.iloc[peak_idx]:.2f} h) ===")
    for eq in H2O2_PROD_EQS:
        col = _rop_col(eq)
        if col in rop_df.columns:
            val = rop_df[col].iloc[peak_idx] / scale
            print(f"  {eq:50s}  {val:.1f} ×10⁶")
    print(f"  {'Total production':50s}  {h2o2_prod.iloc[peak_idx]/scale:.1f} ×10⁶")
    print(f"  {'Total loss':50s}  {h2o2_loss.iloc[peak_idx]/scale:.1f} ×10⁶")

    # ── Panel 2: ISOPOOH / CH3OOH production ─────────────────────
    ax = axes[1]
    isopooh_prod = _safe_sum(rop_df, [_rop_col(eq) for eq in ISOPOOH_PROD_EQS])
    ch3ooh_prod = _safe_sum(rop_df, [_rop_col(eq) for eq in CH3OOH_PROD_EQS])
    isop_oh = _safe_sum(rop_df, [_rop_col(eq) for eq in ISOP_OH_EQS])

    ax.plot(t_hr, isopooh_prod / scale, "g-", lw=1.5, label="RO2+HO2→ISOPOOH (7 channels)")
    ax.plot(t_hr, ch3ooh_prod / scale, "m-", lw=1.5, label="CH3O2+HO2→CH3OOH")
    ax.plot(t_hr, isop_oh / scale, "k-", lw=0.8, alpha=0.5, label="C5H8+OH (ref scale)")
    ax.set_ylabel("ROP  (10$^6$ molec cm$^{-3}$ s$^{-1}$)", fontsize=9)
    ax.set_title("(b) ISOPOOH / CH$_3$OOH Production vs Isoprene+OH", loc="left",
                 fontsize=10, fontweight="bold")
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(True, linestyle="--", alpha=0.3)
    ax.tick_params(labelsize=8)

    # ISOPOOH channel breakdown at peak
    peak_iso = isopooh_prod.idxmax()
    print(f"\n=== ISOPOOH production at peak (t={t_hr.iloc[peak_iso]:.2f} h) ===")
    for eq in ISOPOOH_PROD_EQS:
        col = _rop_col(eq)
        if col in rop_df.columns:
            val = rop_df[col].iloc[peak_iso] / scale
            print(f"  {eq:50s}  {val:.3f} ×10⁶")

    # ── Panel 3: RO2 fate competition ────────────────────────────
    ax = axes[2]
    ro2_ho2 = isopooh_prod  # same as above
    ro2_no_alk = _safe_sum(rop_df, [_rop_col(eq) for eq in RO2_NO_ALKOXY_EQS])
    ro2_no_nit = _safe_sum(rop_df, [_rop_col(eq) for eq in RO2_NO_NITRATE_EQS])
    ro2_no_total = ro2_no_alk + ro2_no_nit

    ax.plot(t_hr, ro2_ho2 / scale, "g-", lw=1.5, label="RO2+HO2→ROOH")
    ax.plot(t_hr, ro2_no_total / scale, "r-", lw=1.5, label="RO2+NO→products")
    ax.plot(t_hr, ro2_no_alk / scale, "r--", lw=1.0, alpha=0.6, label="  → alkoxy+NO2")
    ax.plot(t_hr, ro2_no_nit / scale, "r:", lw=1.0, alpha=0.6, label="  → organic nitrate")
    ax.set_ylabel("ROP  (10$^6$ molec cm$^{-3}$ s$^{-1}$)", fontsize=9)
    ax.set_title("(c) RO2 Fate: HO2 vs NO Pathways (ISOPAO2 + ISOPBO2)", loc="left",
                 fontsize=10, fontweight="bold")
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(True, linestyle="--", alpha=0.3)
    ax.tick_params(labelsize=8)

    # Ratio annotation
    total_ro2 = ro2_ho2 + ro2_no_total
    valid = total_ro2 > 0
    if valid.any():
        ratio = ro2_ho2[valid] / total_ro2[valid]
        print(f"\n=== RO2 fate: fraction to HO2 path ===")
        print(f"  min={ratio.min():.3f}  max={ratio.max():.3f}  mean={ratio.mean():.3f}")

    # ── Panel 4: Radical cycle ───────────────────────────────────
    ax = axes[3]
    ho2_no = _safe_sum(rop_df, [_rop_col(HO2_NO_EQ)])
    ch3ono_photo = _safe_sum(rop_df, [_rop_col(CH3ONO_PHOTO_EQ)])
    isop_oh_total = _safe_sum(rop_df, [_rop_col(eq) for eq in ISOP_OH_EQS])
    h2o2_oh_loss = _safe_sum(rop_df, [_rop_col("H2O2 + OH => HO2")])

    ax.plot(t_hr, ho2_no / scale, "b-", lw=1.5, label="HO2+NO→OH+NO2 (HO2 sink)")
    ax.plot(t_hr, ch3ono_photo / scale, "orange", lw=1.5, label="CH3ONO→HO2+NO (HO2 source)")
    ax.plot(t_hr, isop_oh_total / scale, "k-", lw=0.8, alpha=0.5, label="C5H8+OH (OH sink)")
    ax.plot(t_hr, h2o2_oh_loss / scale, "r--", lw=1.0, label="H2O2+OH→HO2 (H2O2 sink)")
    ax.set_ylabel("ROP  (10$^6$ molec cm$^{-3}$ s$^{-1}$)", fontsize=9)
    ax.set_title("(d) Radical Cycle: HO2 and OH Sources/Sinks", loc="left",
                 fontsize=10, fontweight="bold")
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(True, linestyle="--", alpha=0.3)
    ax.tick_params(labelsize=8)

    # ── Panel 5: OH budget ───────────────────────────────────────
    ax = axes[4]
    # OH sources: HO2+NO, CH3ONO photolysis produces HO2 (not OH directly)
    # But HO2+NO→OH is the main OH source; CH3ONO photolysis is a HO2+NO source
    oh_from_ho2_no = ho2_no  # HO2+NO→OH+NO2
    oh_sink_isop = isop_oh_total
    oh_sink_h2o2 = h2o2_oh_loss

    ax.plot(t_hr, oh_from_ho2_no / scale, "b-", lw=1.5, label="OH source: HO2+NO→OH")
    ax.plot(t_hr, oh_sink_isop / scale, "k-", lw=1.5, label="OH sink: C5H8+OH")
    ax.plot(t_hr, oh_sink_h2o2 / scale, "r-", lw=1.0, label="OH sink: H2O2+OH")
    ax.set_ylabel("ROP  (10$^6$ molec cm$^{-3}$ s$^{-1}$)", fontsize=9)
    ax.set_xlabel("Time (hours)", fontsize=9)
    ax.set_title("(e) OH Budget: Source vs Sinks", loc="left",
                 fontsize=10, fontweight="bold")
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(True, linestyle="--", alpha=0.3)
    ax.tick_params(labelsize=8)

    fig.suptitle(
        "FIXCIT d789025 Exp 14  |  Reaction Rate Diagnostics (ROP)",
        fontsize=12, fontweight="bold", y=0.995,
    )
    plt.savefig(output_path, dpi=200, bbox_inches="tight")
    plt.close()
    print(f"\nSaved: {output_path}")


def main():
    import argparse
    parser = argparse.ArgumentParser(description="Plot ROP diagnostics for FIXCIT simulation")
    parser.add_argument("sim_dir", help="Path to simulation output directory")
    parser.add_argument("--exp", type=int, default=14)
    args = parser.parse_args()

    sim_dir = Path(args.sim_dir).resolve()
    if not sim_dir.is_dir():
        raise FileNotFoundError(f"Simulation directory not found: {sim_dir}")

    rop_csv = sim_dir / "selected_reaction_rates.csv"
    species_csv = sim_dir / "selected_species_concentrations.csv"

    if not rop_csv.exists():
        raise FileNotFoundError(f"ROP CSV not found: {rop_csv}")
    if not species_csv.exists():
        raise FileNotFoundError(f"Species CSV not found: {species_csv}")

    print(f"Loading ROP data: {rop_csv.name}")
    rop_df = pd.read_csv(rop_csv)
    print(f"  {len(rop_df)} rows, {len(rop_df.columns)} columns")
    print(f"  Columns: {list(rop_df.columns[:10])}...")

    print(f"Loading species data: {species_csv.name}")
    species_df = pd.read_csv(species_csv)

    bounds = get_experiment_bounds_from_csv()
    doy_start, doy_end = bounds[args.exp - 1]

    output_path = str(sim_dir / "rop_diagnostic.png")
    plot_rop_diagnostic(rop_df, species_df, doy_start, doy_end, output_path)

    # Print summary statistics
    t_hr = rop_df["time"] / 3600.0
    print(f"\n{'='*60}")
    print(f"ROP Diagnostic Summary")
    print(f"{'='*60}")
    print(f"Simulation duration: {t_hr.iloc[0]:.2f} - {t_hr.iloc[-1]:.2f} h")

    # Peak ROP values
    h2o2_prod = _safe_sum(rop_df, [_rop_col(eq) for eq in H2O2_PROD_EQS])
    isopooh_prod = _safe_sum(rop_df, [_rop_col(eq) for eq in ISOPOOH_PROD_EQS])
    ro2_no = _safe_sum(rop_df, [_rop_col(eq) for eq in RO2_NO_ALKOXY_EQS + RO2_NO_NITRATE_EQS])
    isop_oh = _safe_sum(rop_df, [_rop_col(eq) for eq in ISOP_OH_EQS])

    print(f"\nPeak ROP values (molec/cm3/s):")
    print(f"  HO2+HO2→H2O2:       {h2o2_prod.max():.3e}")
    print(f"  RO2+HO2→ISOPOOH:    {isopooh_prod.max():.3e}")
    print(f"  RO2+NO→products:    {ro2_no.max():.3e}")
    print(f"  C5H8+OH→products:   {isop_oh.max():.3e}")

    if isop_oh.max() > 0:
        print(f"\n  ISOPOOH / Isop+OH at peak:  {isopooh_prod.max()/isop_oh.max()*100:.2f}%")
        print(f"  RO2+NO / Isop+OH at peak:   {ro2_no.max()/isop_oh.max()*100:.2f}%")
        print(f"  H2O2prod / Isop+OH at peak: {h2o2_prod.max()/isop_oh.max()*100:.2f}%")


if __name__ == "__main__":
    main()
