#!/usr/bin/env python3
"""
ROP analysis for the sens0 (unimolecular off) case.

Investigates WHY RO₂ + HO₂ rates are still low even after disabling
unimolecular isomerization reactions. Focuses on:
  1. RO₂ consumption pathways (branching ratios)
  2. HO₂ budget (sources vs sinks)
  3. ISOPOOH formation vs destruction
  4. What actually limits ISOPOOH production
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

# Register ALL rate types
sys.path.insert(0, str(CONVERTER_DIR))
import custom_rates.generic as _cr_converter  # noqa: F401
sys.path.pop(0)
sys.path.insert(0, str(CANTERA_SIM_DIR))
import custom_rates.generic  # noqa: F401

# === Configuration ===
MECH_PATH = SRC_DIR.parents[1] / "mcm" / "mcm_export_0530_ch3ono_chamber_sens0.yaml"
RESULTS_DIR = SRC_DIR / "results" / "sens0"
M_air = 2.455e19  # molec/cm³ at 298K, 1atm

# Unit conversion
AVOGADRO = 6.02214076e23
CM3_PER_M3 = 1e6
MOLEC_PER_KMOL = AVOGADRO * 1e3
CGS_TO_SI_CONC = CM3_PER_M3 / MOLEC_PER_KMOL

# RO₂ species of interest
RO2_SPECIES = ['ISOPAO2', 'ISOPBO2', 'ISOPCO2', 'ISOPDO2', 'NISOPO2',
               'CISOPAO2', 'CISOPCO2', 'ISOP34O2']
ISOPOOH_SPECIES = ["ISOP34OOH", "ISOPAOOH", "ISOPBOOH", "ISOPCOOH", "ISOPDOOH", "NISOPOOH"]
IEPOX_SPECIES = ["IEPOXA", "IEPOXB", "IEPOXC", "HIEPOXB"]

# Time snapshots (seconds)
TIME_SNAPSHOTS = [300, 900, 1800, 3600, 5400, 7200, 9000, 10800, 14400, 18000, 25200, 30600]


def load_mechanism():
    print(f"Loading mechanism: {MECH_PATH}")
    gas = ct.Solution(str(MECH_PATH))
    print(f"  {gas.n_species} species, {gas.n_reactions} reactions")
    return gas


def set_state(gas, conc_row):
    """Set gas state from concentrations (molec/cm³) with N2/O2 background."""
    T = 298.15
    P = 101325.0
    R = 8.314
    C_total = (P / (R * T)) / 1000.0  # kmol/m³

    C = np.zeros(gas.n_species)
    for col in conc_row.index:
        if col == 'time':
            continue
        if col in gas.species_names:
            idx = gas.species_index(col)
            C[idx] = conc_row[col] * CGS_TO_SI_CONC

    C[gas.species_index('N2')] = 0.78 * C_total
    C[gas.species_index('O2')] = 0.21 * C_total
    gas.TPX = T, P, C / C.sum()


def classify_ro2_channel(eq_str, ro2_name):
    """Classify a RO2 reaction channel."""
    if 'HO2' in eq_str and ro2_name in eq_str:
        reactants = eq_str.split('=>')[0] if '=>' in eq_str else eq_str.split('=')[0]
        if 'HO2' in reactants:
            return 'RO2+HO2'
    if '+ NO' in eq_str and ro2_name in eq_str.split('+')[0].split('=')[0]:
        return 'RO2+NO'
    if '+ RO2' in eq_str or '+MACRO2' in eq_str or '+MCO3' in eq_str:
        return 'RO2+RO2'
    if '+ M =' in eq_str or '+M=' in eq_str:
        return 'RO2+M'
    # Unimolecular: RO2 => products (no other reactant)
    if '=>' in eq_str:
        reactants = eq_str.split('=>')[0].strip()
        if reactants == ro2_name:
            return 'unimolecular'
    return 'other'


def analyze_ro2_branching(gas, conc_row):
    """Analyze RO₂ branching ratios at a given time point."""
    fwd = gas.forward_rates_of_progress

    print(f"\n{'='*100}")
    print(f"  RO₂ CONSUMPTION PATHWAY ANALYSIS")
    print(f"{'='*100}")

    # Collect all RO2 data
    all_channels = {}
    for ro2 in RO2_SPECIES:
        if ro2 not in gas.species_names:
            continue
        idx_ro2 = gas.species_index(ro2)
        C_ro2 = gas.concentrations[idx_ro2]
        C_ro2_cgs = C_ro2 / CGS_TO_SI_CONC  # molec/cm³

        channels = []
        for i in range(gas.n_reactions):
            rxn = gas.reaction(i)
            if ro2 in rxn.reactants and rxn.reactants.get(ro2, 0) > 0:
                rate = fwd[i]
                if rate > 1e-35:
                    channels.append((rate, i, rxn.equation))

        if not channels:
            continue

        total_loss = sum(r for r, _, _ in channels)
        channels.sort(reverse=True)

        all_channels[ro2] = {
            'conc_cgs': C_ro2_cgs,
            'conc_si': C_ro2,
            'total_loss': total_loss,
            'channels': channels,
        }

        ppbv = C_ro2_cgs / M_air * 1e9
        pptv = C_ro2_cgs / M_air * 1e12

        # Classify
        class_sums = {}
        for rate, i, eq in channels:
            ctype = classify_ro2_channel(eq, ro2)
            class_sums[ctype] = class_sums.get(ctype, 0) + rate

        print(f"\n  {ro2}: {C_ro2_cgs:.3e} molec/cm³ ({pptv:.2f} pptv)")
        print(f"  Total loss: {total_loss:.4e} kmol/m³/s")
        print(f"    {'Type':14s} {'%':>7s} {'Rate (kmol/m³/s)':>18s}")
        print(f"    {'-'*42}")
        for ctype in ['RO2+HO2', 'RO2+NO', 'RO2+RO2', 'RO2+M', 'unimolecular', 'other']:
            if ctype in class_sums:
                pct = class_sums[ctype] / total_loss * 100
                print(f"    {ctype:14s} {pct:7.2f}% {class_sums[ctype]:18.4e}")

        # Top 5 individual channels
        print(f"    Top channels:")
        for rate, i, eq in channels[:5]:
            pct = rate / total_loss * 100
            print(f"      [{i:4d}] {eq:60s} {pct:6.2f}% {rate:.4e}")

    # Summary across all RO2
    print(f"\n  {'='*60}")
    print(f"  AGGREGATE RO₂ BUDGET")
    print(f"  {'='*60}")

    total_by_class = {}
    total_all = 0.0
    for ro2, data in all_channels.items():
        for rate, i, eq in data['channels']:
            ctype = classify_ro2_channel(eq, ro2)
            total_by_class[ctype] = total_by_class.get(ctype, 0) + rate
            total_all += rate

    if total_all > 0:
        print(f"  {'Type':14s} {'%':>7s} {'Rate':>18s}")
        print(f"  {'-'*42}")
        for ctype in ['RO2+HO2', 'RO2+NO', 'RO2+RO2', 'RO2+M', 'unimolecular', 'other']:
            if ctype in total_by_class:
                pct = total_by_class[ctype] / total_all * 100
                print(f"  {ctype:14s} {pct:7.2f}% {total_by_class[ctype]:18.4e}")
        print(f"  {'TOTAL':14s} {'100.00%':>7s} {total_all:18.4e}")

    return all_channels


def analyze_ho2_budget(gas, conc_row):
    """Analyze HO₂ sources and sinks."""
    fwd = gas.forward_rates_of_progress
    rev = gas.reverse_rates_of_progress

    print(f"\n{'='*100}")
    print(f"  HO₂ BUDGET (Sources & Sinks)")
    print(f"{'='*100}")

    ho2_idx = gas.species_index('HO2')
    C_ho2 = gas.concentrations[ho2_idx]
    C_ho2_cgs = C_ho2 / CGS_TO_SI_CONC
    pptv = C_ho2_cgs / M_air * 1e12
    print(f"  [HO₂] = {C_ho2_cgs:.3e} molec/cm³ ({pptv:.2f} pptv)")

    sources = []
    sinks = []

    for i in range(gas.n_reactions):
        rxn = gas.reaction(i)
        eq = rxn.equation

        # HO2 as product → source
        n_prod = rxn.products.get('HO2', 0)
        if n_prod > 0:
            # Net production = forward rate - reverse rate (if HO2 consumed in reverse)
            n_rev_cons = rxn.reactants.get('HO2', 0)
            net_rate = fwd[i] * n_prod - rev[i] * n_rev_cons
            fwd_rate = fwd[i] * n_prod
            if fwd_rate > 1e-35:
                sources.append((fwd_rate, i, eq))

        # HO2 as reactant → sink
        n_cons = rxn.reactants.get('HO2', 0)
        if n_cons > 0:
            # Net consumption
            n_rev_prod = rxn.products.get('HO2', 0)
            net_cons = fwd[i] * n_cons - rev[i] * n_rev_prod
            fwd_cons = fwd[i] * n_cons
            if fwd_cons > 1e-35:
                sinks.append((fwd_cons, i, eq))

    sources.sort(reverse=True)
    sinks.sort(reverse=True)

    total_source = sum(r for r, _, _ in sources)
    total_sink = sum(r for r, _, _ in sinks)

    print(f"\n  --- HO₂ SOURCES (total: {total_source:.4e} kmol/m³/s) ---")
    for rate, i, eq in sources[:15]:
        pct = rate / total_source * 100 if total_source > 0 else 0
        print(f"  [{i:4d}] {eq:60s} {pct:6.2f}% {rate:.4e}")

    print(f"\n  --- HO₂ SINKS (total: {total_sink:.4e} kmol/m³/s) ---")
    for rate, i, eq in sinks[:15]:
        pct = rate / total_sink * 100 if total_sink > 0 else 0
        # Classify sink type
        if 'NO' in eq and 'HO2' in eq.split('+')[0].split('=')[0]:
            stype = "HO2+NO"
        elif any(ro2 in eq for ro2 in RO2_SPECIES):
            stype = "HO2+RO2"
        elif 'HO2' in eq.split('+')[0].split('=')[0] and 'HO2' in eq:
            stype = "HO2+HO2"
        elif 'OH' in eq:
            stype = "HO2+OH"
        else:
            stype = "other"
        print(f"  [{i:4d}] [{stype:10s}] {eq:50s} {pct:6.2f}% {rate:.4e}")

    if total_sink > 0:
        # Compute competition: HO2+RO2 vs HO2+NO vs HO2+HO2
        ho2_ro2_rate = sum(r for r, i, eq in sinks if any(
            ro2 in gas.reaction(i).reactants for ro2 in RO2_SPECIES))
        ho2_no_rate = sum(r for r, i, eq in sinks
                         if 'NO' in gas.reaction(i).reactants
                         and 'HO2' in gas.reaction(i).reactants)
        ho2_oh_rate = sum(r for r, i, eq in sinks
                         if 'OH' in gas.reaction(i).reactants
                         and 'HO2' in gas.reaction(i).reactants)
        ho2_ho2_rate = sum(r for r, i, eq in sinks
                          if gas.reaction(i).reactants.get('HO2', 0) == 2)

        print(f"\n  --- HO₂ SINK COMPETITION ---")
        print(f"  HO2+RO2 → ISOPOOH: {ho2_ro2_rate:.4e} ({ho2_ro2_rate/total_sink*100:.1f}%)")
        print(f"  HO2+NO:           {ho2_no_rate:.4e} ({ho2_no_rate/total_sink*100:.1f}%)")
        print(f"  HO2+HO2:          {ho2_ho2_rate:.4e} ({ho2_ho2_rate/total_sink*100:.1f}%)")
        print(f"  HO2+OH:           {ho2_oh_rate:.4e} ({ho2_oh_rate/total_sink*100:.1f}%)")
        print(f"  Ratio HO2+RO2 / HO2+NO = {ho2_ro2_rate/ho2_no_rate:.4f}" if ho2_no_rate > 0 else
              "  HO2+NO rate ≈ 0")


def analyze_isopooh_budget(gas, conc_row):
    """Detailed ISOPOOH formation and destruction analysis."""
    fwd = gas.forward_rates_of_progress
    rev = gas.reverse_rates_of_progress

    print(f"\n{'='*100}")
    print(f"  ISOPOOH FORMATION & DESTRUCTION")
    print(f"{'='*100}")

    # Concentrations
    print(f"\n  --- ISOPOOH Concentrations ---")
    total_ppbv = 0
    for sp in ISOPOOH_SPECIES:
        if sp in gas.species_names:
            idx = gas.species_index(sp)
            c_cgs = gas.concentrations[idx] / CGS_TO_SI_CONC
            ppbv = c_cgs / M_air * 1e9
            total_ppbv += ppbv
            print(f"  {sp:14s}: {ppbv:.4f} ppbv  ({c_cgs:.3e} molec/cm³)")
    print(f"  {'TOTAL':14s}: {total_ppbv:.4f} ppbv")

    # Production: all reactions producing any ISOPOOH species
    prod_rxns = []
    for i in range(gas.n_reactions):
        rxn = gas.reaction(i)
        for sp in ISOPOOH_SPECIES:
            n = rxn.products.get(sp, 0)
            if n > 0:
                rate = fwd[i] * n
                if rate > 1e-35:
                    prod_rxns.append((rate, i, rxn.equation, sp, n))
                break  # one entry per reaction

    # Consumption: all reactions consuming any ISOPOOH species
    cons_rxns = []
    for i in range(gas.n_reactions):
        rxn = gas.reaction(i)
        for sp in ISOPOOH_SPECIES:
            n = rxn.reactants.get(sp, 0)
            if n > 0:
                rate = fwd[i] * n
                if rate > 1e-35:
                    cons_rxns.append((rate, i, rxn.equation, sp, n))
                break

    prod_rxns.sort(reverse=True)
    cons_rxns.sort(reverse=True)

    total_prod = sum(r for r, _, _, _, _ in prod_rxns)
    total_cons = sum(r for r, _, _, _, _ in cons_rxns)

    print(f"\n  --- ISOPOOH PRODUCTION (total: {total_prod:.4e} kmol/m³/s) ---")
    for rate, i, eq, sp, n in prod_rxns[:10]:
        pct = rate / total_prod * 100 if total_prod > 0 else 0
        print(f"  [{i:4d}] →{sp:12s} {eq:50s} {pct:6.2f}% {rate:.4e}")

    print(f"\n  --- ISOPOOH DESTRUCTION (total: {total_cons:.4e} kmol/m³/s) ---")
    for rate, i, eq, sp, n in cons_rxns[:10]:
        pct = rate / total_cons * 100 if total_cons > 0 else 0
        print(f"  [{i:4d}] {sp:12s}→ {eq:50s} {pct:6.2f}% {rate:.4e}")

    print(f"\n  --- NET RATE ---")
    net = total_prod - total_cons
    print(f"  Net ISOPOOH production: {net:.4e} kmol/m³/s")
    if total_cons > 0:
        print(f"  Production/Destruction ratio: {total_prod/total_cons:.4f}")
        lifetime = total_ppbv / (total_cons * CGS_TO_SI_CONC / M_air * 1e9) if total_cons > 0 else float('inf')
        # Convert: total_cons is in kmol/m³/s → ppbv/s
        cons_ppbv_s = total_cons / CGS_TO_SI_CONC / M_air * 1e9
        if cons_ppbv_s > 0:
            lifetime_s = total_ppbv / cons_ppbv_s
            print(f"  ISOPOOH lifetime (vs destruction): {lifetime_s:.0f} s ({lifetime_s/60:.1f} min)")


def analyze_ro2_ho2_competition(gas, conc_row):
    """Analyze the competition for HO₂ between RO₂ and NO."""
    fwd = gas.forward_rates_of_progress

    print(f"\n{'='*100}")
    print(f"  RO₂ + HO₂ vs HO₂ + NO COMPETITION")
    print(f"  (This is the key question: why doesn't RO₂ find HO₂?)")
    print(f"{'='*100}")

    # Key concentrations
    ho2_idx = gas.species_index('HO2')
    no_idx = gas.species_index('NO')

    C_ho2 = gas.concentrations[ho2_idx] / CGS_TO_SI_CONC  # molec/cm³
    C_no = gas.concentrations[no_idx] / CGS_TO_SI_CONC

    print(f"\n  [HO₂] = {C_ho2:.3e} molec/cm³ ({C_ho2/M_air*1e12:.2f} pptv)")
    print(f"  [NO]  = {C_no:.3e} molec/cm³ ({C_no/M_air*1e9:.4f} ppbv)")

    # Per-RO2 analysis: k[RO2+HO2]*[HO2] vs k[RO2+NO]*[NO]
    print(f"\n  Per-RO₂ pseudo-first-order loss rates:")
    print(f"  {'RO₂':14s} {'[RO₂] pptv':>12s} {'k·[HO₂]':>12s} {'k·[NO]':>12s} {'k·[HO₂]/k·[NO]':>14s} {'HO₂%':>6s} {'NO%':>6s}")

    for ro2 in RO2_SPECIES:
        if ro2 not in gas.species_names:
            continue
        ro2_idx = gas.species_index(ro2)
        C_ro2 = gas.concentrations[ro2_idx] / CGS_TO_SI_CONC
        ro2_pptv = C_ro2 / M_air * 1e12

        ho2_loss = 0.0
        no_loss = 0.0
        other_loss = 0.0

        for i in range(gas.n_reactions):
            rxn = gas.reaction(i)
            if ro2 not in rxn.reactants:
                continue
            rate = fwd[i]
            if rate < 1e-35:
                continue

            # Classify
            if 'HO2' in rxn.reactants:
                ho2_loss += rate
            elif 'NO' in rxn.reactants:
                no_loss += rate
            else:
                other_loss += rate

        total = ho2_loss + no_loss + other_loss
        if total < 1e-35:
            print(f"  {ro2:14s} {ro2_pptv:12.2f}    (negligible loss)")
            continue

        # Pseudo-first-order rates (s⁻¹) = ROP / [RO₂]_SI
        C_ro2_si = gas.concentrations[ro2_idx]
        k_ho2_eff = ho2_loss / C_ro2_si if C_ro2_si > 0 else 0
        k_no_eff = no_loss / C_ro2_si if C_ro2_si > 0 else 0

        ho2_pct = ho2_loss / total * 100
        no_pct = no_loss / total * 100

        ratio_str = f"{ho2_loss/no_loss:.4f}" if no_loss > 0 else "∞"
        print(f"  {ro2:14s} {ro2_pptv:12.2f} {k_ho2_eff:12.4e} {k_no_eff:12.4e} {ratio_str:>14s} {ho2_pct:6.2f} {no_pct:6.2f}")


def analyze_from_csv():
    """Analyze ROP from the saved CSV files (time-series view)."""
    conc_path = RESULTS_DIR / "selected_species_concentrations.csv"
    rate_path = RESULTS_DIR / "selected_reaction_rates.csv"

    print(f"\n{'='*100}")
    print(f"  TIME-SERIES ANALYSIS FROM SIMULATION CSV")
    print(f"{'='*100}")

    df_conc = pd.read_csv(conc_path)
    df_rate = pd.read_csv(rate_path)
    times = df_conc['time'].values

    print(f"  Simulation: {times[0]:.0f} - {times[-1]:.0f} s ({times[-1]/3600:.2f} h)")

    # 1. ISOPOOH-producing ROP over time
    isopooh_rop_cols = [c for c in df_rate.columns
                        if c.startswith('ROP_') and '=' in c and
                        any(s in c for s in ['ISOPAOOH', 'ISOPBOOH', 'ISOPCOOH',
                                             'ISOPDOOH', 'NISOPOOH', 'ISOP34OOH'])]

    # Separate production (HO2+RO2→ISOPOOH) from consumption (ISOPOOH→...)
    prod_cols = [c for c in isopooh_rop_cols if any(
        f'={s}' in c for s in ['ISOPAOOH', 'ISIPBOOH', 'ISIPCOOH', 'ISIPDOOH',
                                'NISOPOOH', 'ISIP34OOH'])]
    # Actually, check direction: ROP_HO2+ISOPAO2=ISOPAOOH means ISOPAOOH is product
    prod_cols = [c for c in isopooh_rop_cols
                 if any(f'={s}' in c for s in ['ISIPAOOH', 'ISIPBOOH', 'ISIPCOOH',
                                                 'ISIPDOOH', 'NISOPOOH', 'ISIP34OOH'])]

    # More robust: check if ISOPOOH species appears after '='
    prod_cols = []
    cons_cols = []
    for c in isopooh_rop_cols:
        rhs = c.split('=')[1] if '=' in c else ''
        for sp in ISOPOOH_SPECIES:
            if sp in rhs:
                prod_cols.append(c)
                break
        else:
            # Check if ISOPOOH is in reactant side
            lhs = c.split('=')[0].replace('ROP_', '')
            for sp in ISOPOOH_SPECIES:
                if sp in lhs:
                    cons_cols.append(c)
                    break

    print(f"\n  ISOPOOH production ROP columns: {len(prod_cols)}")
    print(f"  ISOPOOH consumption ROP columns: {len(cons_cols)}")

    # Print time series summary
    print(f"\n  {'time(h)':>8s} {'HO₂ pptv':>10s} {'NO ppbv':>10s} "
          f"{'ISOPOOH prod':>14s} {'ISOPOOH cons':>14s} {'Net':>14s} "
          f"{'HO2+NO':>14s} {'CH3ONO phot':>14s}")
    print(f"  {'-'*100}")

    # Find HO2+NO and CH3ONO photolysis columns
    ho2_no_cols = [c for c in df_rate.columns if 'HO2+NO' in c and c.startswith('ROP_')]
    ch3ono_cols = [c for c in df_rate.columns if 'CH3ONO' in c and c.startswith('ROP_')]
    ho2_ro2_cols = [c for c in df_rate.columns
                    if 'HO2' in c and any(ro2 in c for ro2 in RO2_SPECIES)
                    and c.startswith('ROP_') and '=' in c]
    # Actually let's find all ROP_HO2+RO2=ISOPOOH columns
    ho2_ro2_isopooh_cols = [c for c in df_rate.columns
                            if c.startswith('ROP_') and 'HO2' in c
                            and any(f'={s}' in c for s in ISOPOOH_SPECIES)]

    step = max(1, len(df_conc) // 30)
    for i in range(0, len(df_conc), step):
        row_c = df_conc.iloc[i]
        row_r = df_rate.iloc[i]
        t = row_c['time'] / 3600

        ho2_pptv = row_c['HO2'] / M_air * 1e12 if 'HO2' in row_c else 0
        no_ppbv = row_c['NO'] / M_air * 1e9 if 'NO' in row_c else 0

        isopooh_prod = sum(row_r[c] for c in prod_cols)
        isopooh_cons = sum(row_r[c] for c in cons_cols)
        net_isopooh = isopooh_prod - isopooh_cons

        ho2_no_rate = sum(row_r[c] for c in ho2_no_cols)
        ch3ono_rate = sum(row_r[c] for c in ch3ono_cols)

        print(f"  {t:8.2f} {ho2_pptv:10.2f} {no_ppbv:10.4f} "
              f"{isopooh_prod:14.4e} {isopooh_cons:14.4e} {net_isopooh:14.4e} "
              f"{ho2_no_rate:14.4e} {ch3ono_rate:14.4e}")

    # RO2 concentration time series
    print(f"\n  --- RO₂ Concentrations Over Time ---")
    print(f"  {'time(h)':>8s}", end="")
    for ro2 in RO2_SPECIES:
        print(f"  {ro2:>12s}", end="")
    print(f"  {'TOTAL':>12s}")

    for i in range(0, len(df_conc), step):
        row = df_conc.iloc[i]
        t = row['time'] / 3600
        total = 0
        print(f"  {t:8.2f}", end="")
        for ro2 in RO2_SPECIES:
            if ro2 in row.index:
                pptv = row[ro2] / M_air * 1e12
                total += pptv
                print(f"  {pptv:12.2f}", end="")
            else:
                print(f"  {'---':>12s}", end="")
        print(f"  {total:12.2f}")


def main():
    gas = load_mechanism()

    # Load CSV
    conc_path = RESULTS_DIR / "selected_species_concentrations.csv"
    df_conc = pd.read_csv(conc_path)
    times = df_conc['time'].values
    print(f"  Simulation: {times[0]:.0f} - {times[-1]:.0f} s ({times[-1]/3600:.2f} h)")
    print(f"  Output points: {len(times)}, step: {times[1]-times[0]:.0f} s")

    # Analyze at selected snapshots
    for t_snap in TIME_SNAPSHOTS:
        row_idx = int(np.argmin(np.abs(times - t_snap)))
        actual_t = times[row_idx]
        conc_row = df_conc.iloc[row_idx]

        print(f"\n\n{'#'*100}")
        print(f"# TIME = {actual_t:.0f} s ({actual_t/3600:.2f} h)")
        print(f"{'#'*100}")

        # Key species concentrations
        key_species = ["OH", "HO2", "NO", "NO2", "O3", "CH3ONO", "H2O2", "C5H8"]
        print(f"\n  --- Key Species ---")
        for sp in key_species:
            if sp in conc_row.index:
                c = conc_row[sp]
                ppbv = c / M_air * 1e9
                print(f"  {sp:14s}: {c:12.4e} molec/cm³  ({ppbv:.4f} ppbv)")

        set_state(gas, conc_row)

        # 1. RO₂ branching
        analyze_ro2_branching(gas, conc_row)

        # 2. HO₂ budget
        analyze_ho2_budget(gas, conc_row)

        # 3. ISOPOOH budget
        analyze_isopooh_budget(gas, conc_row)

        # 4. Competition analysis
        analyze_ro2_ho2_competition(gas, conc_row)

    # Time-series from CSV
    analyze_from_csv()

    print(f"\n{'='*100}")
    print(f"  ANALYSIS COMPLETE")
    print(f"{'='*100}")


if __name__ == "__main__":
    main()
