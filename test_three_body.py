#!/usr/bin/env python3
"""
Test how Cantera handles three-body reactions with custom efficiencies.
Try inline map format for efficiencies.
"""

import cantera as ct
import numpy as np
import tempfile
import os

# Use inline map format exactly as documented
yaml_content = """units: {length: cm, time: s, quantity: molec, activation-energy: K}

species:
- name: A
  composition: {H: 1}
  thermo: {model: constant-cp, T0: 298.15, h0: 0, s0: 0, cp0: 0}
- name: B
  composition: {H: 2}
  thermo: {model: constant-cp, T0: 298.15, h0: 0, s0: 0, cp0: 0}
- name: M1
  composition: {N: 1}
  thermo: {model: constant-cp, T0: 298.15, h0: 0, s0: 0, cp0: 0}
- name: M2
  composition: {O: 1}
  thermo: {model: constant-cp, T0: 298.15, h0: 0, s0: 0, cp0: 0}

phases:
- name: gas
  thermo: ideal-gas
  species: [A, B, M1, M2]
  kinetics: gas
  reactions:
  - equation: A + M <=> B + M
    type: three-body
    rate-constant: {A: 1.0e-10, b: 0.0, Ea: 0.0}
    default-efficiency: 0.0
    efficiencies: {M1: 1.0}
  - equation: A + M1 <=> B + M1
    rate-constant: {A: 1.0e-10, b: 0.0, Ea: 0.0}
"""

with tempfile.NamedTemporaryFile(mode='w', suffix='.yaml', delete=False) as f:
    f.write(yaml_content)
    temp_file = f.name

try:
    gas = ct.Solution(temp_file)
    print(f"Reactions: {gas.n_reactions}")
    for i in range(gas.n_reactions):
        r = gas.reaction(i)
        print(f"  {i}: {r.equation}")
        print(f"     type: {type(r.rate).__name__}")
    print()

    T, P = 298.15, 101325.0

    # Test 1: Vary M1, no M2
    print("=" * 60)
    print("Test 1: Varying M1 (M2=0), default-efficiency=0")
    print("=" * 60)
    for m1 in [0.1, 0.5, 1.0]:
        X = np.zeros(gas.n_species)
        X[gas.species_index('A')] = 1e-10
        X[gas.species_index('M1')] = m1
        X = X / X.sum()
        gas.TPX = T, P, X

        rop_3b = gas.forward_rates_of_progress[0]
        rop_elem = gas.forward_rates_of_progress[1]
        c_a = gas.concentrations[gas.species_index('A')]
        c_m1 = gas.concentrations[gas.species_index('M1')]

        print(f"\nM1={m1:.1f}: [A]={c_a:.3e}, [M1]={c_m1:.3e}")
        print(f"  3-body ROP = {rop_3b:.4e}")
        print(f"  elementary ROP = {rop_elem:.4e}")
        print(f"  ratio (3b/elem) = {rop_3b/rop_elem:.4f}")

    # Test 2: M1 + M2 mix (M2 should NOT contribute)
    print()
    print("=" * 60)
    print("Test 2: M1 + M2 present, M2 has eff=0 (default)")
    print("=" * 60)
    for m1, m2 in [(0.5, 0.5), (0.3, 0.7)]:
        X = np.zeros(gas.n_species)
        X[gas.species_index('A')] = 1e-10
        X[gas.species_index('M1')] = m1
        X[gas.species_index('M2')] = m2
        X = X / X.sum()
        gas.TPX = T, P, X

        rop_3b = gas.forward_rates_of_progress[0]
        rop_elem = gas.forward_rates_of_progress[1]
        c_m1 = gas.concentrations[gas.species_index('M1')]
        c_m2 = gas.concentrations[gas.species_index('M2')]

        print(f"\nM1={m1:.1f}, M2={m2:.1f}: [M1]={c_m1:.3e}, [M2]={c_m2:.3e}")
        print(f"  3-body ROP = {rop_3b:.4e}")
        print(f"  elementary ROP = {rop_elem:.4e}")
        print(f"  ratio (3b/elem) = {rop_3b/rop_elem:.4f}")
        print(f"  If M2 contributed, ROP would be {rop_elem * (1 + m2/m1):.4e}")

    # Test 3: M2 also has eff=1.0
    print()
    print("=" * 60)
    print("Test 3: Both M1 and M2 have eff=1.0")
    print("=" * 60)

    yaml2 = yaml_content.replace(
        "efficiencies: {M1: 1.0}",
        "efficiencies: {M1: 1.0, M2: 1.0}"
    )
    with tempfile.NamedTemporaryFile(mode='w', suffix='.yaml', delete=False) as f:
        f.write(yaml2)
        temp2 = f.name

    gas2 = ct.Solution(temp2)
    X = np.zeros(gas2.n_species)
    X[gas2.species_index('A')] = 1e-10
    X[gas2.species_index('M1')] = 0.3
    X[gas2.species_index('M2')] = 0.7
    X = X / X.sum()
    gas2.TPX = T, P, X

    rop_3b2 = gas2.forward_rates_of_progress[0]
    c_m1_2 = gas2.concentrations[gas2.species_index('M1')]
    c_m2_2 = gas2.concentrations[gas2.species_index('M2')]
    print(f"\nM1=0.3, M2=0.7 (both eff=1.0): [M1]={c_m1_2:.3e}, [M2]={c_m2_2:.3e}")
    print(f"  3-body ROP = {rop_3b2:.4e}")

    os.unlink(temp2)

finally:
    os.unlink(temp_file)
