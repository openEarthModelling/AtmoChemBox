# Conversion impact — 14.5.0 → 14.8.0 (assessed 2026-11-01)

Empirical probe: ran the repo's own pipeline against these files
(`scripts/extract_gas_phase.py` + `geoschem_tuvx_photolysis.convert_mech`,
the exact in-process path `scripts/geoschem_het_freeze.py` uses). Full
findings live in the 2026-11-01 session report; the actionable summary:

## Confirmed upstream deltas

| change | rows | converter status |
|---|---|---|
| new gas `MDL + OH = HCOOH + HO2 : 2.4d-12` | 1 | converts out of the box (plain Arrhenius) |
| C3H8+OH A fix 1.97d-12→1.97d-11 (GCARR_abc) | 1 | flows through existing extractor |
| K_CLD(1..5) + HOCl/HOBr+SO2 diagnostic products | 9 | products flow through; rates unchanged |
| new het family `SO2uptkby{H2O2,O3,TMIO2,NO2,CH2O}(State_Het)` | 5 | UNREGISTERED → corrupt fallback rows |
| new het `HMSDecomp`/`HMSOxidation(State_Het)` | 2 | UNREGISTERED → corrupt fallback rows |
| new cloud row `CH2O = MDL : K_MDL` | 1 | leaks into the GAS extract (bare name, no parens — matches no `HETEROGENEOUS_PATTERNS` entry) and mints `K_MDL` as a fake species on both sides |

All 96 existing rate functions (32 gas + 64 het) are upstream-unchanged;
`rateLawUtilFuncs.F90` is byte-identical; photolysis/TUV-x untouched;
WRF/MCM families untouched.

## Required converter work (new 7th het family `gc-het-so2-mp`-shaped)

1. `scripts/extract_gas_phase.py` — add `K_MDL` to `HETEROGENEOUS_PATTERNS`.
2. `parsers/rate_registry/heterogeneous.py` — register the 8 functions
   (hand-authored het-params tables, physics hardcoded in Fortran):
   - `SO2uptkby*` = K_MT-shaped: `Ars_L1k(xArea(SUL)+xArea(ORC), γ_SO2_*)`
     with new **rh>=50** gate (existing gates are rh>=35); the 4
     limited-educt variants add the `kIIR1Ltd(C(oxidant), C(SO2), k)` fold —
     both kernels already live in Julia `GeosHetRates` (`ars_l1k`,
     `kiir1_ltd`; `HO2uptk1stOrd` already sums the same SUL=8+ORC=10 pair).
     Order-2 rows keep both gas educts in the equation (state-second-order,
     like the P2 halide gas-educt rows) → remember the `ODE_X^(N-1)` unit
     fold (order 3 for `HMS + OH + SO2`).
   - `HMSDecomp`/`HMSOxidation` = K_CLD-chain-shaped passthrough of scenario
     params `KaqHMS`/`KaqHMS2` (upstream computes them in SetStateHet from
     pH/Fe/Mn/ionic strength/T).
   - `K_MDL` = new closed-form (`Cloud_CH2O_MDL` in fullchem_SulfurChemFuncs):
     k = Y'(MDL,CH2O ratios, FC, TK, LWC) — state-dependent (reads MDL/CH2O
     concentrations), needs tick-refresh from state; sits in the cloud block.
3. `scripts/geoschem_het_freeze.py` — census pins 1080→~1089 (post-freeze
   arithmetic TBD: +8 kept rows, K_MDL row, strip decisions for the new
   order-2/3 rows).
4. Julia `GeosHetRates.jl` — new shard + handlers; HetScenario fields
   (`gamma_SO2_*`×5, `KaqHMS`, `KaqHMS2`, K_MDL inputs FC/LWC already
   exist for K_CLD, SUL/ORC already indexable in xArea/xRadi).
5. Tests per the 3-step recipe (registry EXPECTED_FUNCTIONS + Julia
   recomputation vs Fortran bodies).

Pre-existing (NOT a 14.8.0 regression): the CLI `.kpp` path chokes on any
`#MINVERSION x.y.z` line (grammar has no rule for it) — irrelevant to the
frozen pipeline, which converts the 2-line gas wrapper or the raw `.eqn`.
