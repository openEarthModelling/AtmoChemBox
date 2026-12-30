# GEOS-Chem interface chemistry validation

Use the [M1 to M4 regression runner](interface_regression.md) for a fresh
report with both repository revisions, raw evidence and offline replay.
The measurements below describe the original M3 run.

Tested on 2026-12-30 with Julia 1.12.7 and the ChemMechSim 1.5.0 checkout
at `abe1aaf`. A version number alone does not identify the interface API.
Use the [runner instructions](../julia_runner/README.md#run-fullchem-interface-chemistry)
for normal operation.

## Scope and ownership

| Frozen input | Species | Channels | Default and verification |
| --- | ---: | ---: | --- |
| Fullchem 14.8.0 standard | 363 | 123 | Interfaces. Full row checks, KPP and 4 d depletion |
| Fullchem 14.8.0 unstripped | 363 | 123 | Interfaces. Same checks with dynamic co-reactants |
| Fullchem 14.5.0 | 357 | 115 | Legacy. Explicit interfaces passed row checks and 1 h diurnal comparison |
| Hg 14.8.0 | 43 | 35 | Separate opt-in Julia API. Cloud kernels, Fortran and a 30 min box |

Only the two validated 14.8.0 fullchem digests select the interface path automatically.
The CLI accepts `--backend legacy` for explicit rollback. Both backends
keep zero uptake as the default scenario. The interface runner starts
without loading the old heterogeneous dispatcher. It shares the GEOS
environment, term parser and pure aerosol, cloud and halide kernels.
The isolated trajectory test checks that the legacy module is absent.

The [source table](../julia_runner/src/GEOS_Chem/interfaces/sources.tsv)
has 273 distinct source channels. The 123 paired records include both
co-reactant layouts. The [loader](../julia_runner/src/GEOS_Chem/interfaces/inventory.jl)
checks file digest, reaction comment, channel, index, function, equation,
order, educt ownership and term count. It retains all 1,089 reaction
positions per 14.8.0 variant. Gas and photolysis retain 966 positions.
Only the new interface steps contribute rates and stoichiometry for the
other 123. A layer from another compiled box fails before initialization.

G1, G1b, G2, G3 and G4 have 42, 15, 5, 41 and 5 rows respectively.
Their 164 terms can each expand to several aerosol bins. Surface uptake
uses area density and velocity. Grid-mean cloud frequencies already
include cloud exposure. Branching and row-wide limits act once, with
pre-limit contributions available separately. G5 includes six sea-salt
transfer rows. G6 includes six cloud sulfur rows, two HMS rows and MDL.
All 290 input parameters are bound at zero and every 60 s. The live
concentration powers retain the YAML kinetic orders. Each conversion
from CGS to SI uses `k_si = k_cgs * (6.02214076e17)^(order - 1)`.

The host supplies the 11 `KHETI_SLA` coefficients. These tests use
[prescribed_scenario](../julia_runner/src/GEOS_Chem/state/scenarios.jl)
and its overrides. The adapter multiplies the selected value by area
with the original gates. The Julia box does not diagnose this table.
The state and depletion fixtures derive the cloud chemistry chain from
the current concentrations. They retain prescribed sea-salt acid flags.
A run that supplies new host fields requires its own validation.

## Row and reference checks

[Source tests](../julia_runner/test/test_interface_sources.jl) use a common
dual-number multiplier on each row's non-area inputs to isolate its actual
compiled contribution to every species. Eight active or limiting scenarios
and an off case exercise all 361 fullchem declarations at least once.
The live state differs from the refresh state. Diagnostics and the compiled
RHS agree with the direct Julia reference within relative tolerance 1e-10
and absolute tolerance zero. The uptake tests cover RH boundaries, area
scaling, complementary N₂O₅ branching, pH, limiting and tail order.
The R784 test matches the compiled Fortran coefficient in all 218 cases
per variant. Disabling uptake gives identical initial gas RHS values.

[The KPP test](../julia_runner/test/interface_kpp.jl) checks the hashes of
the generated Rates and Function files. It compiles them with gfortran
and the original sulfur and MDL kernels. It supplies pH, liquid water and
metals directly. This isolates the reaction formulas from the transport
host. The test uses marine, low-alkalinity, nighttime and stratospheric
states. It sums the split R814 and R821 channels into their KPP slots,
includes external educt consumption exactly once and compares 121
progress rates and 352 shared variable-species sources. Fixed gases and
unmatched bookkeeping species are excluded.

| Largest relative difference over both variants | Progress | Net source |
| --- | ---: | ---: |
| Legacy direct Julia vs original KPP | 3.656e-5 | 5.104e-5 |
| Interfaces vs legacy direct Julia | 5.554e-16 | 6.911e-14 |
| Interfaces vs original KPP | 3.656e-5 | 5.104e-5 |
| Interfaces vs KPP after numerical alignment | 6.905e-16 | 6.911e-14 |

R870 and HOBr give the largest original KPP discrepancies. The same
outlier IDs occur for both Julia paths. The last row separately aligns
`FOUR_R_T`, `FOUR_RGASLATM_T`, `EIGHT_RSTARG_T` and π. It verifies the
generated default-real `0.8` multiplier for SOAIE at R870 before accounting
for its rounding. These adjustments affect only the comparison. Nonzero
`SRHOCl` and `SRHOBr` add sources outside the frozen YAML. A separate
KPP probe checks their increments. The runner assumes both are zero.

One legacy symbolic edge differs from its own direct reference. At
0.5 molecule/cm³ SALAAL and 2.5e9 molecule/cm³ HCl, the old symbolic
K_MT(2) expression at 288 K leaves a 2e-7 s⁻¹ residual. The new path,
direct Julia and KPP give exactly zero below 1 molecule/cm³. For zero
gas the bare coefficients can differ across implementations while
progress is exactly zero. The comparison uses progress.

## Depletion and budgets

The 24 solves use the same initial state per variant, Rodas5P, the
diurnal photolysis table, a 60 s refresh and a 60 s output grid.
Each duration starts afresh. The two production solves use relative
tolerance 1e-6 and absolute tolerance 1e-12 mol/m³. A third solve runs
legacy with 1e-8 and 1e-14 mol/m³. For each species the admissible
maximum absolute error is the largest of 1e-5 times the maximum absolute
legacy concentration, 1e-11 mol/m³ and five times the maximum absolute
difference between the two legacy solves.

Every comparison passed for 363 of 363 species. There were no first
threshold crossings or failed solves. Each 4 d comparison covers 5,761
samples. The largest ratio of absolute error to its species limit was as
follows.

| Duration | Standard | Unstripped |
| --- | ---: | ---: |
| 60 s | 1.324e-12 (NO₂) | 2.702e-10 (O₂) |
| 1 h | 3.682e-11 (CH₄) | 3.325e-10 (O₂) |
| 24 h | 2.677e-8 (O₃) | 3.325e-10 (O₂) |
| 4 d | 3.631e-7 (O₃) | 9.208e-9 (O₃) |

At 4 d the O₃ errors were 8.749e-18 and 2.219e-19 mol/m³ against
limits of 2.410e-11 mol/m³. The respective noise estimates were
5.089e-13 and 3.663e-13 mol/m³. The largest absolute differences
between integrated channel progress values were 7.032e-19 and
1.726e-20 mol/m³, both at R783. Trace Br dipped to -1.293e-17
and -6.196e-18 mol/m³, within solver absolute tolerance. The comparison
retains these signed values.

[The trajectory harness](../julia_runner/test/run_interface_trajectory.jl)
integrates mass action with five-point Gauss-Legendre quadrature on the
dense interpolant of each accepted solver step. It holds coefficients
through the end of the step and recomputes them from the post-refresh
state. The output records the six reservoirs and any stripped gases after the tick. These are
numerical integrals, with interpolation and solver errors. Sampling
the saved pre-withdrawal state every 60 s would count the first stripped
withdrawal twice and miss rapid within-step depletion in the native ODE.

The standard variant has 42 rows with stripped educts and 19 dynamic co-reactant
rows. As in the legacy experiment, depleted baths use a held Euler
withdrawal capped at available inventory. Consumption demand can exceed
that withdrawal. The unstripped mechanism retains all 61 co-reactants in
mass action and uses no Euler correction. K_MT(1) and (4) consume two
alkalinity equivalents with a first-order dependence on the reservoir.
All six K_MT integrals stop growing after 60 s in this case.

The unstripped SALAAL and SALCAL demands agree with the inventory losses
to 0.0192% and 0.00125%. This passes the additional 0.1% quadrature
sanity check. The corresponding errors fall to 0.00138% and 0.000504%
with tighter tolerances. In the standard box, integrated demand is
5.501e-10 mol/m³ for each bin, while the available stocks are only
1.460e-12 and 3.650e-12 mol/m³.

| Material family | Standard change after 4 d | Unstripped change after 4 d |
| --- | ---: | ---: |
| N | -0.21354% | -0.21350% |
| S | -2.02e-15 relative | -4.25e-15 relative |
| Cl | +0.01151% | -1.95e-13 relative |
| Br | +107.84% | +1.32e-14 relative |
| I | No initial inventory | No initial inventory |

The standard Br inventory increased from 3.32108e-11 to 6.90266e-11
mol/m³. Both Julia backends reproduce this increase. The harness records
the actual pre-to-post withdrawal for each of nine stripped species.
Integrated demand minus actual withdrawal was 1.11401e-11 mol/m³ for
BrSALA, 2.46756e-11 for BrSALC and 3.49938e-17 for HBr. Accounting for
these exchanges leaves 9.12e-18 mol/m³ of unexplained Br drift. The
corresponding Cl residual is 5.51e-18 mol/m³. These are diagnostic
adjustments only. Concentrations retain the original Euler convention.
For a material halogen budget use the unstripped mechanism.

The [family calculation](../julia_runner/test/compare_interface_trajectories.py)
uses formulas from the species database with explicit tracer supplements.
It excludes inert N₂ and production/loss counters. R887 consumes NO₂
without a nitrogen product. R878 converts IDN to IONITA. Other gas and
lumped rows can also affect the totals. The table reports inventories,
without assigning all residuals to any one reaction. The input lacks a
complete elemental composition table. The interface ledger verifies the
listed material tracers for each step. 37 standard, 28 unstripped and 36
older fullchem rows have no verified material family. They record an empty
family map and an explicit reason. Charge and site checks stay active.
R784 records external water and stripped educts have signed external
consumption. Other unassigned exchanges remain unknown.

## Timing and memory

[The benchmark](../julia_runner/test/benchmark_interfaces.jl) ran on a shared
192-logical-CPU Sapphire Rapids host. Julia, OpenBLAS, MKL and OpenMP
each used one thread. The harness discards a warm-up per backend and
variant. Five interleaved trials each build a fresh box and time a
separate 1 h diurnal `het` solve using an already compiled system with
fresh state and callbacks. It verifies all 363 species after each pair.
The table gives median seconds with ranges and median allocated MiB.
Build includes reading and validating YAML and lowering the
mechanism. Solve includes ODE problem construction.

| Variant and backend | Build (s) | Solve (s) | Build (MiB) | Solve (MiB) |
| --- | ---: | ---: | ---: | ---: |
| Standard legacy | 2.242 [2.218, 2.320] | 1.968 [1.930, 2.098] | 462.33 | 219.64 |
| Standard interfaces | 2.172 [1.689, 2.238] | 2.041 [1.902, 2.102] | 464.49 | 241.88 |
| Unstripped legacy | 2.355 [2.347, 2.385] | 2.152 [2.055, 2.197] | 464.37 | 220.16 |
| Unstripped interfaces | 2.345 [2.127, 2.394] | 2.125 [1.996, 2.163] | 467.05 | 242.78 |

All 20 timed solves and four warm-ups passed. The timed solves reported
zero compilation time. Peak RSS was 2.215 GiB for the whole process.
Initial one-minute system load was 49.54. The profile and timings were
collected separately.

Standalone profiles of the standard box put about 70% of sampled
build time in `mtkcompile`. ODE problem construction accounts for
about 43% of sampled hot runtime. Jacobian evaluation dominates the
remaining solver work. The timing ranges overlap. The interface runs
allocate more memory per solve. These results establish the cost of this
workload on a shared host and do not establish an overall speedup.

## Other versions and limitations

Fullchem 14.5.0 has no MDL row, so it cannot produce the 14.8.0 KPP
scenario export. In the regular 1 h diurnal smoke test the two 14.5.0
runs agreed for all 357 species at the exported precision and tolerances.
There is no 4 d or same-state full KPP qualification for this version.

[Hg](../julia_runner/src/GEOS_Chem/interfaces/hg.jl) has 18 organic
and 17 inorganic cloud channels. HgCl₂ has only the organic channel.
The caller must supply `fracOrgAer`. Default rates follow the YAML
γ and molecular-weight argument order. Use `kpp_wrapper=true` to match
the reversed arguments of the original Fortran wrappers. At 0.2 cloud
fraction the tested loss frequencies are 1.57470e-5 and 6.59882e-5 s⁻¹
respectively. The box test changes the fraction at 60 s and conserves Hg
to relative tolerance 1e-12 over 30 min. Its 23 photolysis rates stay
zero. A driven Hg photolysis experiment is outside this validation.

## Regression coverage

ChemMechSim passed 4,799 checks including the 387 interface checks.
The host's existing gas, heterogeneous-rate and environment tests passed
3,151, 2,647 and 278 checks respectively. The selected Python tests
passed 654 checks with one existing warning about the missing
`atoms.kpp` include. The new source, uptake, volume, Hg, R784 and
same-state KPP tests passed 12,246, 11,277, 424, 7,775, 696 and 600
checks respectively. The full-box tests passed both 1 h frozen runs,
the cross-system and fixed-bath rejection checks and disabled-chemistry
comparisons. The standard 1 h diurnal CLI export has identical initial
and bath files on both backends. Its 61 rows and 147 columns agree to
6.2e-16 maximum relative difference.

## Reproduce from the repository root

The Fortran checks require gfortran and the local `kpp_reference_box/mech`
and generated `kpp_reference_box/gen` inputs. All comparison output goes
to a fresh directory. Normal production solves omit flux instrumentation.

```sh
set -e
export JULIA_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
CMS=/path/to/ChemMechSim.jl
julia --project="$CMS" -e 'using Pkg; Pkg.test()'
for test in test_geos_rates test_geos_het_rates test_statechain test_interface_uptake \
    test_interface_volume test_interface_sources test_geos_interface_box interface_kpp
do
    julia --project="$CMS" "julia_runner/test/$test.jl"
done
julia --project="$CMS" julia_runner/test/test_geos_interfaces.jl --fortran
julia --project="$CMS" julia_runner/test/test_interface_hg.jl --fortran --box
julia --project="$CMS" julia_runner/test/benchmark_interfaces.jl
uv run --python 3.12 --no-project --with musica --with pvlib --with lark --with sympy \
    --with ruamel.yaml --with cantera --with pandas --with matplotlib --with pytest \
    --with rich python -m pytest -q tests/test_fullchem_freeze_unstripped.py \
    tests/test_het_*.py tests/test_kpp_phase1_export.py tests/test_runner_structure.py

dest=$(mktemp -d)
for variant in bath native
do
    name=geoschem_fullchem_het_1480
    if [ "$variant" = native ]; then name=${name}_unstripped; fi
    runner=julia_runner/test/run_interface_trajectory.jl
    julia --project="$CMS" "$runner" "$name" "$dest/$variant/noise" --backend legacy --tight
    julia --project="$CMS" "$runner" "$name" "$dest/$variant/legacy" --backend legacy
    julia --project="$CMS" "$runner" "$name" "$dest/$variant/interfaces" --backend interfaces
done
uv run --python 3.12 --no-project --with pandas --with ruamel.yaml \
    python julia_runner/test/compare_interface_trajectories.py "$dest"
```

The comparison writes `states`, `metrics`, `integrals`, `alkalinity` and
`families` CSVs plus standard-variant `withdrawals` and `exchange` files for 60, 3,600, 86,400 and 345,600 seconds. Metrics include
each peak and its time, numerical noise, limit, observed error and pass
flag. Concentrations and integrated progress use mol/m³. The script
reports the first threshold crossing and exits unsuccessfully if any
species fails.
