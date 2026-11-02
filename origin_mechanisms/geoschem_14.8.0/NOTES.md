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

## Status: COMPLETE (2026-11-01)

All five work items above are done; the 14.8.0 family is fully wired:

1. ✅ extract: `K_MDL` in `HETEROGENEOUS_PATTERNS` + `--family` (commit
   a478352); 14.8.0 extracts pinned at 946 gas / 121 het rows.
2. ✅ registry: the 8 functions registered (commit 3f63b6b) —
   `SO2uptkby*` ride `gc-het-uptake` (γ refs `gamma_SO2_*`, gate `rh>=50`,
   `state-second-order` + `kii-limiting: educt` on the 4 order-2 rows,
   TMIO2 order 1), `HMSDecomp`/`HMSOxidation` ride the FLAT
   `gc-het-so2-mp` (`kparam: KaqHMS|KaqHMS2`), `K_MDL` rides the FLAT
   `gc-het-cloud-mdl`.  Python contract: `tests/test_het_so2_mp_params.py`.
3. ✅ freeze scripts parameterized (commit 63e45bd); first 14.8.0 freezes
   committed (34253a8): het 1089 / tuvx 966 rows, byte-gated via
   `bash scripts/convert_geoschem.sh geoschem_14.8.0`.
4. ✅ Julia runtime (P4, commits 423f94e..9249462):
   `julia_runner/src/het/so2mp.jl` (`GeosSo2MP` pure passthrough with the
   order-3 ODE_X² fold; `GeosCloudMDL` = the `Cloud_CH2O_MDL` closed form
   over scenario FC/LWC/T + state MDL/CH2O), the `kii_limiting` field on
   `GeosHetUptake` (the SO2uptkby* rows INVERT the kIIR1Ltd argument
   order — Fortran :1237/:1262/:1287/:1312), `rh>=50` gate, 7 new
   `HetScenario` fields, parser handlers + `het_box.jl` wiring.
5. ✅ tests: the P4 block in `julia_runner/test/test_geos_het_rates.jl`
   (219 checks green — recomputes vs Fortran transcriptions, the exact-8×
   kii-limiting inversion pin, fixture decomposition 8 rows × 8 states at
   rel err 0.0, the 14.8.0 census 1089) + the Python contract suite.

Index row + output pins: `origin_mechanisms/README.md` §"GEOS-Chem
fullchem — geoschem_14.8.0".

---

# carbon mechanism — vendored 2026-11-02

The carbon mechanism (CH4/CO budget tracking, replaced the retired CH4/CO2/
tagCO simulations in 14.1.0) — `KPP/carbon/` upstream, vendored read-only:

| file | upstream (geoschem/geos-chem tag `14.8.0`, path `KPP/carbon/`) | md5 | verdict |
|---|---|---|---|
| `carbon.eqn` | `KPP/carbon/carbon.eqn` | `7560f93b4d09b047bd38fa485550cf19` | MATCH (contents-API base64 md5) |
| `carbon.kpp` | `KPP/carbon/carbon.kpp` | `3fcdc4e89fa26d0856ca9977c6ab3c81` | MATCH |
| `carbon_Funcs.F90` | `KPP/carbon/carbon_Funcs.F90` | `11e2c1987faf93595a40bf6b0b1ab0ff` | MATCH |

`atoms.kpp`/`commonIncludeVars.H` are the already-vendored shared copies
(14.8.0 family). The mechanism is TINY: 15 species (10 `#DEFVAR` diagnostics
+ 5 `#DEFFIX` prescribed/placeholder) and 8 equations in two banner groups
(TROP CHEM 5 / STRAT CHEM 3).

Conversion shape (no fullchem-style extract needed — zero het rows):

- The conversion feeds `carbon.eqn` directly (the grammar still chokes on
  `#MINVERSION` in the `carbon.kpp` root — the known pre-existing CLI
  `.kpp` limitation, irrelevant here).
- 2 inline Arrhenius rows `A·exp(c/T)·TROP`: the `TROP` 0/1 troposphere
  toggle is folded to 1 (SUN-precedent — documented in the YAML description;
  the strat regime is carried by the separate k_Strat slots, which default 0).
- 6 host-slot rows `k_Trop(1..3)` / `k_Strat(1..3)`: the rates are NOT
  chemistry — the arrays are filled each step by
  `carbon_ComputeRateConstants` from HEMCO host fields (P(CO) fluxes,
  diurnal OH factor, strat loss rates). Converted as `custom-rate` class
  `geoschem-host-rate` carrying the slot name (isomorphic to WRF's
  `wrf-photolysis` J-channel placeholders); scenario inputs at runtime,
  default 0 → structural zero. `k_Trop(2)` = the `GC_OHCO()` closed form
  (JPL 15-10 Troe-sum, carbon_Funcs.F90 :432-480) is documented on the row
  note but stays a host slot — faithful to the KPP file, where the row
  references only the array element.
- The `#DEFFIX` species (FixedOH/FixedCl externally supplied;
  DummyCH4trop/DummyCH4strat/DummyNMVOC set to 1 molec/cm3 by the driver —
  the KPP "trick" for production-rate rows) stay ordinary species in the
  YAML; their prescribed values are box-scenario side (educt_conc /
  xinit_defaults), same treatment as the het option-B prescribed educts.

