#!/usr/bin/env python3
"""
RO₂ Unimolecular Isomerization Analysis for FIXCIT Chamber Simulation.

Investigates the competing pathways of isoprene-derived RO₂ radicals:
  - Unimolecular isomerization (1,5-H shift, 1,6-H shift) → HPALD → IEPOX
  - RO₂ + HO₂ → ISOPOOH (observed product)
  - RO₂ + NO → alkoxy / nitrate

Questions:
  1. Which unimolecular reactions dominate RO₂ loss?
  2. Are the rate constants physically reasonable vs literature?
  3. Is the branching ratio RO₂+HO₂ vs unimolecular consistent with observations?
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

# Register rate types
sys.path.insert(0, str(CONVERTER_DIR))
import custom_rates.generic as _cr_converter  # noqa
sys.path.pop(0)
sys.path.insert(0, str(CANTERA_SIM_DIR))
import custom_rates.generic  # noqa

# === Configuration ===
MECH_PATH = SRC_DIR.parents[1] / "mcm" / "mcm_export_0530_ch3ono_chamber_0605.yaml"
RESULTS_DIR = SRC_DIR / "results" / "sim_ch3ono_0605"

M_air = 2.455e19  # molec/cm³ at 298K, 1atm
AVOGADRO = 6.02214076e23
CM3_PER_M3 = 1e6
MOLEC_PER_KMOL = AVOGADRO * 1e3
CGS_TO_SI_CONC = CM3_PER_M3 / MOLEC_PER_KMOL

# Primary RO₂ species from isoprene + OH
PRIMARY_RO2 = ['ISOPAO2', 'ISOPBO2', 'ISOPCO2', 'ISOPDO2', 'NISOPO2']
# Cis/trans isomer RO₂
CIS_TRANS_RO2 = ['CISOPAO2', 'CISOPCO2', 'TISOPA', 'TISOPC']
ALL_RO2 = PRIMARY_RO2 + CIS_TRANS_RO2


def load_gas():
    print(f"Loading mechanism: {MECH_PATH}")
    gas = ct.Solution(str(MECH_PATH))
    return gas


def set_state_from_conc(gas, conc_row, T=298.15):
    P = 101325.0
    R = 8.314
    C_total = (P / (R * T)) / 1000.0
    C = np.zeros(gas.n_species)
    for col in conc_row.index:
        if col == 'time':
            continue
        if col in gas.species_names:
            C[gas.species_index(col)] = conc_row[col] * CGS_TO_SI_CONC
    C[gas.species_index('N2')] = 0.78 * C_total
    C[gas.species_index('O2')] = 0.21 * C_total
    gas.TPX = T, P, C / C.sum()


def find_all_ro2_reactions(gas):
    """Find ALL reactions involving each RO₂ species and classify them."""
    results = {}
    for ro2 in ALL_RO2:
        if ro2 not in gas.species_names:
            continue
        channels = {
            'unimolecular': [],   # RO₂ => products (no +NO, +HO2, +M)
            'ho2': [],            # RO₂ + HO₂ => products
            'no': [],             # RO₂ + NO => products
            'no3': [],            # RO₂ + NO₃ => products
            'ro2_ro2': [],        # RO₂ + RO₂ => products
            'three_body': [],     # RO₂ + M => products
            'other': [],
        }
        for i in range(gas.n_reactions):
            rxn = gas.reaction(i)
            reactants = rxn.reactants
            if ro2 not in reactants:
                continue

            eq = rxn.equation
            co_reactants = [sp for sp in reactants if sp != ro2]

            if len(co_reactants) == 0:
                # Pure unimolecular: RO₂ => products
                channels['unimolecular'].append((i, eq))
            elif 'HO2' in co_reactants:
                channels['ho2'].append((i, eq))
            elif 'NO3' in co_reactants:
                channels['no3'].append((i, eq))
            elif 'NO' in co_reactants:
                channels['no'].append((i, eq))
            elif 'M' in co_reactants and len(co_reactants) == 1:
                channels['three_body'].append((i, eq))
            else:
                # Check if it's RO₂ + RO₂ (self/cross reaction)
                other_ro2 = [sp for sp in co_reactants if sp != 'M']
                if other_ro2:
                    channels['other'].append((i, eq))
                else:
                    channels['other'].append((i, eq))

        results[ro2] = channels
    return results


def get_rate_constant_info(gas, rxn_idx):
    """Extract rate constant and type info from a reaction."""
    rxn = gas.reaction(rxn_idx)
    rate = rxn.rate
    rate_type = type(rate).__name__

    info = {
        'index': rxn_idx,
        'equation': rxn.equation,
        'rate_type': rate_type,
    }

    # Try to get Arrhenius parameters
    if hasattr(rate, 'pre_exponential_factor'):
        info['A'] = rate.pre_exponential_factor
        info['b'] = rate.temperature_exponent if hasattr(rate, 'temperature_exponent') else 0
        info['Ea'] = rate.activation_energy if hasattr(rate, 'activation_energy') else 0
    elif hasattr(rate, 'rate'):
        inner = rate.rate
        if hasattr(inner, 'pre_exponential_factor'):
            info['A'] = inner.pre_exponential_factor
            info['b'] = inner.temperature_exponent if hasattr(inner, 'temperature_exponent') else 0
            info['Ea'] = inner.activation_energy if hasattr(inner, 'activation_energy') else 0

    # Get YAML input data for more details
    try:
        input_data = rxn.input_data
        info['input_type'] = input_data.get('type', 'unknown')
        if 'rate-constant' in input_data:
            rc = input_data['rate-constant']
            info['A_yaml'] = rc.get('A', None)
            info['b_yaml'] = rc.get('b', None)
            info['Ea_yaml'] = rc.get('Ea', None)
    except (NotImplementedError, AttributeError):
        pass

    return info


def main():
    gas = load_gas()
    print(f"Mechanism: {gas.n_species} species, {gas.n_reactions} reactions\n")

    # Find RO₂ reactions
    ro2_rxns = find_all_ro2_reactions(gas)

    # Load simulation data
    conc_path = RESULTS_DIR / "selected_species_concentrations.csv"
    rate_path = RESULTS_DIR / "selected_reaction_rates.csv"
    df_conc = pd.read_csv(conc_path)
    df_rate = pd.read_csv(rate_path)

    available_times = df_conc['time'].values

    # Time snapshots: before CH3ONO injection (t<1h) and after (t>1h)
    time_snapshots = [300, 600, 900, 1800, 2700, 3600, 4200, 5400, 7200, 9000]

    # ================================================================
    # PART 1: Detailed reaction list for each RO₂
    # ================================================================
    print("=" * 90)
    print("  PART 1: RO₂ REACTION INVENTORY")
    print("=" * 90)

    for ro2 in PRIMARY_RO2:
        if ro2 not in ro2_rxns:
            continue
        channels = ro2_rxns[ro2]
        print(f"\n{'─'*70}")
        print(f"  {ro2}")
        print(f"{'─'*70}")

        total_rxns = sum(len(v) for v in channels.values())
        print(f"  Total reactions: {total_rxns}")

        for category, rxns in channels.items():
            if not rxns:
                continue
            print(f"\n  {category.upper()} ({len(rxns)} reactions):")
            for idx, eq in rxns:
                info = get_rate_constant_info(gas, idx)
                rate_str = ""
                if 'A_yaml' in info and info['A_yaml'] is not None:
                    rate_str = f"  A={info['A_yaml']:.3e}"
                    if info.get('b_yaml') is not None:
                        rate_str += f"  b={info['b_yaml']}"
                    if info.get('Ea_yaml') is not None:
                        rate_str += f"  Ea={info['Ea_yaml']}K"
                elif 'A' in info:
                    rate_str = f"  A={info['A']:.3e}"
                type_str = info.get('input_type', info.get('rate_type', ''))
                print(f"    [{idx:4d}] {eq}")
                print(f"           type={type_str}{rate_str}")

    # ================================================================
    # PART 2: ROP at each time snapshot - branching ratio analysis
    # ================================================================
    print(f"\n\n{'='*90}")
    print(f"  PART 2: RO₂ BRANCHING RATIO ANALYSIS OVER TIME")
    print(f"{'='*90}")

    for t_snap in time_snapshots:
        row_idx = int(np.argmin(np.abs(available_times - t_snap)))
        actual_t = available_times[row_idx]
        conc_row = df_conc.iloc[row_idx]

        set_state_from_conc(gas, conc_row)
        fwd_rop = gas.forward_rates_of_progress

        T = gas.T
        print(f"\n{'#'*80}")
        print(f"# t = {actual_t:.0f}s ({actual_t/3600:.2f}h)  T = {T:.2f}K")

        # Key species context
        for sp, unit in [('HO2', 'pptv'), ('NO', 'ppbv'), ('NO2', 'ppbv'), ('C5H8', 'ppbv'), ('CH3ONO', 'ppbv')]:
            if sp in conc_row.index:
                c = conc_row[sp]
                if unit == 'pptv':
                    val = c / M_air * 1e12
                else:
                    val = c / M_air * 1e9
                print(f"#   {sp}: {val:.3f} {unit}")

        for ro2 in PRIMARY_RO2:
            if ro2 not in ro2_rxns:
                continue
            idx_ro2 = gas.species_index(ro2)
            C_ro2 = gas.concentrations[idx_ro2]
            C_ro2_cgs = C_ro2 / CGS_TO_SI_CONC  # molec/cm³

            if C_ro2_cgs < 1e3:
                continue

            channels = ro2_rxns[ro2]
            print(f"\n  {ro2}: [C] = {C_ro2_cgs:.3e} molec/cm³ ({C_ro2_cgs/M_air*1e12:.2f} pptv)")

            # Compute ROP for each channel category
            total_loss = 0.0
            cat_rates = {}
            all_rxns_with_rates = []

            for category, rxns in channels.items():
                cat_total = 0.0
                for idx, eq in rxns:
                    rate = fwd_rop[idx]
                    cat_total += rate
                    all_rxns_with_rates.append((rate, idx, eq, category))
                cat_rates[category] = cat_total
                total_loss += cat_total

            if total_loss < 1e-30:
                continue

            # Print summary by category
            print(f"    {'Category':20s} {'ROP (kmol/m³/s)':>18s} {'Fraction':>10s} {'Rate constant (1/s)':>22s}")
            print(f"    {'─'*72}")

            for category in ['unimolecular', 'ho2', 'no', 'three_body', 'no3', 'ro2_ro2', 'other']:
                if category not in cat_rates or cat_rates[category] < 1e-30:
                    continue
                frac = cat_rates[category] / total_loss * 100
                # Effective first-order rate constant: k_eff = ROP / [RO₂]
                k_eff = cat_rates[category] / C_ro2 if C_ro2 > 0 else 0
                print(f"    {category:20s} {cat_rates[category]:18.4e} {frac:9.2f}% {k_eff:22.4e}")

            # Detailed unimolecular reactions
            uni_rxns = [(r, i, e, c) for r, i, e, c in all_rxns_with_rates
                        if c == 'unimolecular' and r > 1e-30]
            if uni_rxns:
                uni_rxns.sort(reverse=True)
                print(f"\n    Unimolecular reactions detail:")
                for rate, idx, eq, _ in uni_rxns:
                    frac = rate / total_loss * 100
                    k_eff = rate / C_ro2
                    info = get_rate_constant_info(gas, idx)
                    a_yaml = info.get('A_yaml', info.get('A', '?'))
                    b_yaml = info.get('b_yaml', info.get('b', '?'))
                    ea_yaml = info.get('Ea_yaml', info.get('Ea', '?'))
                    print(f"      [{idx:4d}] {eq}")
                    print(f"             ROP={rate:.3e}  ({frac:.2f}%)  k_eff={k_eff:.3e}/s  A={a_yaml} b={b_yaml} Ea={ea_yaml}K")

    # ================================================================
    # PART 3: Literature comparison - are unimolecular rates reasonable?
    # ================================================================
    print(f"\n\n{'='*90}")
    print(f"  PART 3: UNIMOLECULAR RATE CONSTANT ANALYSIS")
    print(f"{'='*90}")

    # Set standard conditions for rate constant extraction
    T_std = 298.15
    # Get unimolecular rate constants at 298K from YAML data
    print(f"\n  Unimolecular isomerization rate constants at T = {T_std}K:")
    print(f"  (MCM v3.3.1 values vs literature)\n")

    for ro2 in PRIMARY_RO2:
        if ro2 not in ro2_rxns:
            continue
        channels = ro2_rxns[ro2]
        uni_rxns = channels.get('unimolecular', [])
        if not uni_rxns:
            continue

        print(f"  {ro2}:")
        for idx, eq in uni_rxns:
            info = get_rate_constant_info(gas, idx)
            a_yaml = info.get('A_yaml', None)
            b_yaml = info.get('b_yaml', 0)
            ea_yaml = info.get('Ea_yaml', 0)

            if a_yaml is not None:
                # k = A * T^b * exp(-Ea/T)
                b_val = b_yaml if b_yaml is not None else 0
                ea_val = ea_yaml if ea_yaml is not None else 0
                k_298 = a_yaml * T_std**b_val * np.exp(-ea_val / T_std)
                # Half-life
                if k_298 > 0:
                    t_half = np.log(2) / k_298
                    t_str = f"t½ = {t_half:.2e}s ({t_half:.4f}s)"
                else:
                    t_str = "t½ = inf"
                print(f"    [{idx:4d}] {eq}")
                print(f"           A = {a_yaml:.3e}, b = {b_val}, Ea = {ea_val}K")
                print(f"           k(298K) = {k_298:.3e}/s  ({t_str})")
            else:
                # Custom rate type
                input_type = info.get('input_type', 'unknown')
                print(f"    [{idx:4d}] {eq}  (type={input_type}, cannot compute k analytically)")

    # ================================================================
    # PART 4: Time-series of key branching ratios from simulation CSV
    # ================================================================
    print(f"\n\n{'='*90}")
    print(f"  PART 4: TIME-SERIES BRANCHING RATIOS (from simulation output)")
    print(f"{'='*90}")

    rop_cols = [c for c in df_rate.columns if c.startswith('ROP_')]

    # For each RO2, find HO2 channel and unimolecular channel ROPs
    for ro2 in PRIMARY_RO2:
        ho2_cols = [c for c in rop_cols if f'HO2+{ro2}=' in c]
        no_cols = [c for c in rop_cols if f'{ro2}+NO=' in c]
        # Unimolecular: equation is just "RO2 => product"
        uni_pattern = f'{ro2}=>'
        uni_cols = [c for c in rop_cols if uni_pattern in c and f'+{ro2}' not in c and 'HO2' not in c and 'NO' not in c]

        if not ho2_cols and not uni_cols:
            continue

        print(f"\n  {ro2} branching over time:")
        print(f"  {'time(s)':>8s} {'HO2 channel':>14s} {'NO channel':>14s} {'Unimolecular':>14s} {'Total':>14s} {'HO2%':>6s} {'Uni%':>6s}")
        print(f"  {'─'*80}")

        for i in range(0, len(df_rate), 5):
            row = df_rate.iloc[i]
            t = row['time']
            ho2_rop = sum(row[c] for c in ho2_cols)
            no_rop = sum(row[c] for c in no_cols)
            uni_rop = sum(row[c] for c in uni_cols)
            total = ho2_rop + no_rop + uni_rop

            if total < 1e-30:
                continue

            ho2_pct = ho2_rop / total * 100
            uni_pct = uni_rop / total * 100
            print(f"  {t:8.0f} {ho2_rop:14.3e} {no_rop:14.3e} {uni_rop:14.3e} {total:14.3e} {ho2_pct:6.2f} {uni_pct:6.2f}")

    # ================================================================
    # PART 5: Sensitivity analysis - what if unimolecular rates were lower?
    # ================================================================
    print(f"\n\n{'='*90}")
    print(f"  PART 5: SENSITIVITY - EFFECT OF UNIMOLECULAR RATE ON ISOPOOH")
    print(f"{'='*90}")

    # At t=5400s (1.5h), compute what ISOPOOH production would be
    # if unimolecular rates were reduced by various factors
    t_target = 5400
    row_idx = int(np.argmin(np.abs(available_times - t_target)))
    conc_row = df_conc.iloc[row_idx]
    set_state_from_conc(gas, conc_row)
    fwd_rop = gas.forward_rates_of_progress

    print(f"\n  At t = {t_target}s ({t_target/3600:.1f}h):")
    print(f"  Current ISOPOOH production rate (from HO2 channel):")

    total_isopooh_prod = 0.0
    for ro2 in PRIMARY_RO2:
        channels = ro2_rxns.get(ro2, {})
        for idx, eq in channels.get('ho2', []):
            rate = fwd_rop[idx]
            total_isopooh_prod += rate
            c_ro2 = gas.concentrations[gas.species_index(ro2)]
            print(f"    {ro2}: ROP = {rate:.4e} kmol/m³/s  ([{ro2}] = {c_ro2/CGS_TO_SI_CONC:.3e} molec/cm³)")

    # Total unimolecular loss
    total_uni = 0.0
    for ro2 in PRIMARY_RO2:
        channels = ro2_rxns.get(ro2, {})
        for idx, eq in channels.get('unimolecular', []):
            total_uni += fwd_rop[idx]

    print(f"\n  Total ISOPOOH production: {total_isopooh_prod:.4e} kmol/m³/s")
    print(f"  Total unimolecular loss:  {total_uni:.4e} kmol/m³/s")
    print(f"  Ratio (uni/ISOPOOH_prod): {total_uni/total_isopooh_prod:.2f}×")

    # What fraction of RO2 is "wasted" to unimolecular?
    total_ro2_loss = 0.0
    for ro2 in PRIMARY_RO2:
        idx_ro2 = gas.species_index(ro2)
        C_ro2 = gas.concentrations[idx_ro2]
        for i in range(gas.n_reactions):
            rxn = gas.reaction(i)
            if ro2 in rxn.reactants:
                total_ro2_loss += fwd_rop[i]

    uni_frac = total_uni / total_ro2_loss * 100 if total_ro2_loss > 0 else 0
    ho2_frac = total_isopooh_prod / total_ro2_loss * 100 if total_ro2_loss > 0 else 0

    print(f"\n  RO₂ loss budget:")
    print(f"    Unimolecular: {uni_frac:.1f}%")
    print(f"    RO₂+HO₂:     {ho2_frac:.1f}%")
    print(f"    RO₂+NO:       {(total_ro2_loss - total_uni - total_isopooh_prod)/total_ro2_loss*100:.1f}%")

    print(f"\n  If unimolecular rates were reduced to X% of current:")
    for factor in [0.5, 0.2, 0.1, 0.0]:
        reduced_uni = total_uni * factor
        # The RO2 saved from unimolecular would redistribute to HO2/NO channels
        # Simple estimate: assume proportional redistribution
        remaining_loss = total_ro2_loss - total_uni + reduced_uni
        ho2_fraction_current = total_isopooh_prod / (total_ro2_loss - total_uni + total_isopooh_prod)
        new_ho2 = ho2_fraction_current * (total_ro2_loss - reduced_uni)
        ratio = new_ho2 / total_isopooh_prod if total_isopooh_prod > 0 else float('inf')
        print(f"    {factor*100:5.1f}%: ISOPOOH production ~{ratio:.2f}× current")

    print(f"\n{'='*90}")
    print("  ANALYSIS COMPLETE")
    print(f"{'='*90}")


if __name__ == "__main__":
    main()
