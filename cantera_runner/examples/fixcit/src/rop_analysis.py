#!/usr/bin/env python3
"""
Comprehensive ROP (Rate of Progress) analysis for ISOPOOH and IEPOX species.

Loads the simulation output and the Cantera mechanism to find ALL reactions
involving these species, then computes their ROP at multiple time points.
"""

import sys
from pathlib import Path
import numpy as np
import pandas as pd

SRC_DIR = Path(__file__).resolve().parent
REPOS_DIR = SRC_DIR.parents[4]
CONVERTER_DIR = REPOS_DIR / "kpp-cantera-converter_geoschem" / "cantera_runner"
CANTERA_SIM_DIR = REPOS_DIR / "cantera-simulator"

import cantera as ct

# Register ALL rate types: converter has external-input-photolysis
sys.path.insert(0, str(CONVERTER_DIR))
import custom_rates.generic as _cr_converter  # noqa: F401
sys.path.pop(0)

sys.path.insert(0, str(CANTERA_SIM_DIR))
import custom_rates.generic  # noqa: F401

# === Configuration ===
MECH_PATH = SRC_DIR.parents[1] / "mcm" / "mcm_isoprene_ch3ono_chamber.yaml"
RESULTS_DIR = SRC_DIR.parent / "results" / "sim_ch3ono"

# Target species groups
ISOPOOH_SPECIES = ["ISOP34OOH", "ISOPAOOH", "ISOPBOOH", "ISOPCOOH", "ISOPDOOH", "NISOPOOH"]
IEPOX_SPECIES = ["IEPOXA", "IEPOXB", "IEPOXC", "HIEPOXB"]
TARGET_SPECIES = ISOPOOH_SPECIES + IEPOX_SPECIES

# Time snapshots for analysis (seconds from experiment start)
TIME_SNAPSHOTS = [300, 600, 1200, 1800, 2700, 3600, 5400, 7200, 9000]

# Unit conversion constants
AVOGADRO = 6.02214076e23
CM3_PER_M3 = 1e6
MOLEC_PER_KMOL = AVOGADRO * 1e3
CGS_TO_SI_CONC = CM3_PER_M3 / MOLEC_PER_KMOL  # molec/cm³ → kmol/m³


def load_gas():
    print(f"Loading mechanism: {MECH_PATH}")
    gas = ct.Solution(str(MECH_PATH))
    return gas


def find_target_reactions(gas):
    """Find ALL reactions that produce or consume any target species."""
    producers = {s: [] for s in TARGET_SPECIES}
    consumers = {s: [] for s in TARGET_SPECIES}

    for i in range(gas.n_reactions):
        rxn = gas.reaction(i)
        eq = rxn.equation
        reactants = rxn.reactants
        products = rxn.products

        for sp in TARGET_SPECIES:
            if sp in products and products.get(sp, 0) > 0:
                producers[sp].append((i, eq, products[sp]))
            if sp in reactants and reactants.get(sp, 0) > 0:
                consumers[sp].append((i, eq, reactants[sp]))

    return producers, consumers


def set_state_from_conc(gas, conc_row):
    """Set gas state from simulation concentrations (molec/cm³) with N2/O2 background."""
    T = 298.15
    P = 101325.0
    R = 8.314  # J/(mol·K)
    C_total = (P / (R * T)) / 1000.0  # kmol/m³ total at T,P

    C = np.zeros(gas.n_species)
    for col in conc_row.index:
        if col == 'time':
            continue
        if col in gas.species_names:
            idx = gas.species_index(col)
            C[idx] = conc_row[col] * CGS_TO_SI_CONC

    # Add N2/O2 background
    C[gas.species_index('N2')] = 0.78 * C_total
    C[gas.species_index('O2')] = 0.21 * C_total

    gas.TPX = T, P, C / C.sum()


def print_species_budget(gas, producers, consumers, species_list, label, conc_row):
    """Print detailed ROP budget for a group of species."""
    print(f"\n{'='*90}")
    print(f"  {label} BUDGET ANALYSIS")
    print(f"{'='*90}")

    # Print species concentrations
    print(f"\n--- Concentrations ---")
    for sp in species_list:
        if sp in conc_row.index:
            c_molec = conc_row[sp]
            # Convert to ppbv: [X]/[M] * 1e9, where M = P/(kB*T) in molec/cm³
            M_air = 2.455e19  # molec/cm³ at 298K, 1atm
            ppbv = c_molec / M_air * 1e9
            print(f"  {sp:14s}: {c_molec:12.4e} molec/cm³  ({ppbv:.4f} ppbv)")

    fwd_rop = gas.forward_rates_of_progress
    rev_rop = gas.reverse_rates_of_progress
    net_rop = fwd_rop - rev_rop

    total_production = 0.0
    total_consumption = 0.0

    # Collect production reactions with rates
    print(f"\n--- PRODUCTION REACTIONS ---")
    prod_entries = []
    seen_prod = set()
    for sp in species_list:
        for idx, eq, stoich in producers[sp]:
            key = (idx, sp)
            if key in seen_prod:
                continue
            seen_prod.add(key)
            rate = fwd_rop[idx] * stoich
            if rate > 1e-30:
                prod_entries.append((rate, idx, sp, eq, stoich, fwd_rop[idx]))

    prod_entries.sort(reverse=True)
    for rate, idx, sp, eq, stoich, raw_rop in prod_entries:
        total_production += rate
        print(f"  [{idx:4d}] {sp:12s} += {stoich:.0f}  |  {eq}")
        print(f"         ROP = {raw_rop:12.4e} kmol/m³/s  ×{stoich:.0f} → contribution = {rate:.4e}")

    # Collect consumption reactions
    print(f"\n--- CONSUMPTION REACTIONS ---")
    cons_entries = []
    seen_cons = set()
    for sp in species_list:
        for idx, eq, stoich in consumers[sp]:
            key = (idx, sp)
            if key in seen_cons:
                continue
            seen_cons.add(key)
            rate = fwd_rop[idx] * stoich
            if rate > 1e-30:
                cons_entries.append((rate, idx, sp, eq, stoich, fwd_rop[idx]))

    cons_entries.sort(reverse=True)
    for rate, idx, sp, eq, stoich, raw_rop in cons_entries:
        total_consumption += rate
        print(f"  [{idx:4d}] {sp:12s} -= {stoich:.0f}  |  {eq}")
        print(f"         ROP = {raw_rop:12.4e} kmol/m³/s  ×{stoich:.0f} → contribution = {rate:.4e}")

    print(f"\n--- SUMMARY ---")
    print(f"  Total production:    {total_production:12.4e} kmol/m³/s")
    print(f"  Total consumption:   {total_consumption:12.4e} kmol/m³/s")
    net = total_production - total_consumption
    print(f"  Net rate:            {net:12.4e} kmol/m³/s")
    if total_consumption > 0:
        print(f"  P/C ratio:          {total_production/total_consumption:.4f}")

    return total_production, total_consumption


def print_ro2_fate(gas, conc_row):
    """Print RO2 branching analysis."""
    fwd_rop = gas.forward_rates_of_progress
    ro2_species = ['ISOPAO2', 'ISOPBO2', 'ISOPCO2', 'ISOPDO2', 'NISOPO2']

    print(f"\n--- RO2 FATE (Branching Ratios) ---")
    for ro2 in ro2_species:
        idx_ro2 = gas.species_index(ro2)
        C_ro2 = gas.concentrations[idx_ro2]

        if C_ro2 < 1e-30:
            print(f"  {ro2}: [C] ≈ 0, skip")
            continue

        channels = []
        total_loss = 0.0
        for i in range(gas.n_reactions):
            rxn = gas.reaction(i)
            if ro2 in rxn.reactants:
                rate = fwd_rop[i]
                total_loss += rate
                channels.append((rate, i, rxn.equation))

        if total_loss < 1e-30:
            continue

        channels.sort(reverse=True)

        # Classify channels
        ho2_frac = 0.0
        no_frac = 0.0
        thermal_frac = 0.0
        uni_frac = 0.0
        other_frac = 0.0

        for rate, i, eq in channels:
            if 'HO2' in eq and ro2 in eq:
                ho2_frac += rate / total_loss * 100
            elif '+ NO' in eq:
                no_frac += rate / total_loss * 100
            elif '+ M' in eq:
                thermal_frac += rate / total_loss * 100
            elif '=>' in eq and '+' not in eq.split('=>')[0]:
                uni_frac += rate / total_loss * 100
            else:
                other_frac += rate / total_loss * 100

        print(f"\n  {ro2}: [C] = {C_ro2:.4e} kmol/m³ ({C_ro2/CGS_TO_SI_CONC:.3e} molec/cm³)")
        print(f"    Total loss rate: {total_loss:.4e} kmol/m³/s")
        print(f"    {'Channel':60s} {'%':>6s} {'ROP':>14s}")
        print(f"    {'-'*82}")
        for rate, i, eq in channels:
            frac = rate / total_loss * 100
            print(f"    [{i:4d}] {eq:54s} {frac:6.2f}% {rate:14.4e}")


def main():
    gas = load_gas()
    print(f"Mechanism: {gas.n_species} species, {gas.n_reactions} reactions")

    producers, consumers = find_target_reactions(gas)

    print(f"\n  ISOPOOH species: {ISOPOOH_SPECIES}")
    print(f"  IEPOX species:   {IEPOX_SPECIES}")
    for sp in TARGET_SPECIES:
        n_prod = len(producers[sp])
        n_cons = len(consumers[sp])
        print(f"  {sp:14s}: {n_prod:3d} prod rxns, {n_cons:3d} cons rxns")

    # Load simulation data
    conc_path = RESULTS_DIR / "selected_species_concentrations.csv"
    rate_path = RESULTS_DIR / "selected_reaction_rates.csv"
    print(f"\nLoading: {conc_path}")
    df_conc = pd.read_csv(conc_path)
    print(f"Loading: {rate_path}")
    df_rate = pd.read_csv(rate_path)

    available_times = df_conc['time'].values
    print(f"Simulation: {available_times[0]:.0f} - {available_times[-1]:.0f} s ({available_times[-1]/3600:.2f} h)")
    print(f"Output points: {len(available_times)}, step: {available_times[1]-available_times[0]:.0f} s")

    # Analyze at each snapshot
    for t_snap in TIME_SNAPSHOTS:
        row_idx = int(np.argmin(np.abs(available_times - t_snap)))
        actual_t = available_times[row_idx]
        conc_row = df_conc.iloc[row_idx]

        print(f"\n{'#'*90}")
        print(f"# TIME = {actual_t:.0f} s ({actual_t/3600:.2f} h)")
        print(f"{'#'*90}")

        # Key radical/NOx concentrations
        key_species = ["OH", "HO2", "NO", "NO2", "O3", "CH3ONO", "H2O2", "C5H8"]
        M_air = 2.455e19
        print(f"\n--- Key Species ---")
        for sp in key_species:
            if sp in conc_row.index:
                c = conc_row[sp]
                ppbv = c / M_air * 1e9
                print(f"  {sp:14s}: {c:12.4e} molec/cm³  ({ppbv:.4f} ppbv)")

        # Set gas state and analyze
        set_state_from_conc(gas, conc_row)

        # ISOPOOH budget
        print_species_budget(gas, producers, consumers, ISOPOOH_SPECIES,
                             "ISOPOOH (all isomers)", conc_row)

        # IEPOX budget
        print_species_budget(gas, producers, consumers, IEPOX_SPECIES,
                             "IEPOX (all isomers)", conc_row)

        # RO2 fate
        print_ro2_fate(gas, conc_row)

    # === Time-series summary from simulation CSV ===
    print(f"\n\n{'='*90}")
    print(f"  TIME-SERIES: ISOPOOH formation ROP from simulation output")
    print(f"{'='*90}")

    rop_cols = [c for c in df_rate.columns if c.startswith('ROP_')]
    isopooh_rop = [c for c in rop_cols if any(
        s in c.upper() for s in ['ISOPAOOH', 'ISOPBOOH', 'ISOPCOOH', 'ISOPDOOH', 'NISOPOOH', 'ISOP34OOH']
    ) and '=' in c]

    if isopooh_rop:
        # Print every 5th row to keep output manageable
        print(f"\n{'time(s)':>8s}", end="")
        for c in isopooh_rop:
            short = c.replace('ROP_', '')
            print(f"  {short:>35s}", end="")
        print(f"  {'TOTAL_PROD':>12s}")

        for i in range(0, len(df_rate), 5):
            row = df_rate.iloc[i]
            t = row['time']
            print(f"{t:8.0f}", end="")
            total = 0.0
            for c in isopooh_rop:
                v = row[c]
                total += v
                print(f"  {v:35.4e}", end="")
            print(f"  {total:12.4e}")

    # ISOPOOH consumption ROP
    isopooh_cons = []
    for sp in ['ISOPAOOH', 'ISOPBOOH', 'ISOPCOOH', 'ISOPDOOH', 'NISOPOOH', 'ISOP34OOH']:
        isopooh_cons.extend([c for c in rop_cols if sp in c and f'={sp}' not in c and sp in c.split('=')[0] if '=' in c])

    # HO2 + NO (competes with RO2+HO2)
    ho2_no_cols = [c for c in rop_cols if 'HO2+NO' in c]
    ch3ono_cols = [c for c in rop_cols if 'CH3ONO' in c]

    print(f"\n--- HO2 Budget: Key competing reactions ---")
    print(f"{'time(s)':>8s}  {'HO2+NO→NO2+OH':>16s}  {'CH3ONO→HO2+NO':>16s}")
    for i in range(0, len(df_rate), 5):
        row = df_rate.iloc[i]
        t = row['time']
        ho2_no = sum(row[c] for c in ho2_no_cols) if ho2_no_cols else 0
        ch3ono = sum(row[c] for c in ch3ono_cols) if ch3ono_cols else 0
        print(f"{t:8.0f}  {ho2_no:16.4e}  {ch3ono:16.4e}")

    # ISOPOOH concentrations over time
    print(f"\n--- ISOPOOH Concentrations Over Time ---")
    print(f"{'time(s)':>8s}", end="")
    for sp in ISOPOOH_SPECIES:
        print(f"  {sp:>14s}", end="")
    print(f"  {'TOTAL_ppbv':>12s}")
    for i in range(0, len(df_conc), 5):
        row = df_conc.iloc[i]
        t = row['time']
        print(f"{t:8.0f}", end="")
        total_ppbv = 0.0
        for sp in ISOPOOH_SPECIES:
            c = row[sp] if sp in row.index else 0
            ppbv = c / M_air * 1e9
            total_ppbv += ppbv
            print(f"  {ppbv:14.4f}", end="")
        print(f"  {total_ppbv:12.4f}")

    print(f"\n{'='*90}")
    print("  ANALYSIS COMPLETE")
    print(f"{'='*90}")


if __name__ == "__main__":
    main()
