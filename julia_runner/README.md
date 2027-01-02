# ChemMechSim box-model runners — WRF-Chem / GEOS-Chem / MCM (this repository)

Box-model runs of every mechanism family this repository's converter emits:
WRF-Chem KPP mechanisms (`parsers/rate_registry/wrf.py` — the WRF rate-function
registry), the GEOS-Chem fullchem gas/het/tuvx freezes, and the MCM isoprene
tuvx chain. The Julia drivers and host modules live in this folder.
The 14.8.0 fullchem interface backend needs a ChemMechSim checkout
with `ChemMechSim.Interfaces` and gas row replacement support.

Layout (2026-11-01 split, stage-b shards same day; family tree 2026-11-05;
photolysis core de-hosted 2026-11-06):
`src/` — BoxCore.jl (shared box core — incl. `find_mech_yaml`/`print_summary`,
the driver helpers), the shared photolysis core `Photolysis.jl` (module
`PhotolysisCore` — the family-neutral `Photolysis` rate type; every entry point
includes it ONCE, into the enclosing scope, BEFORE any family root), beside two
INDEPENDENT family trees: `GEOS_Chem/` (GEOS_Chem_Gas.jl gas family root over
`gas/{laws,symbolic,parse}.jl`; GEOS_Chem_Het.jl het runtime
over `het/{kernels,gammas,terms,uptake,kmt,kcld,so2mp,parse,layer}.jl`; the
hosted env module GEOS_Chem_State.jl — module `GEOS_Chem_State`: HetScenario +
the SET_SO2 equilibrium chain + scenario machinery — over
`state/{common,aq_chain,met,ions,hplus,halides,so2_chain,scenarios}.jl`; and
family-root `host.jl`, the gas+het handler-table combiner) and `WRF_Chem/`
(WRF_Chem.jl WRF extension over flat `laws/symbolic/parse.jl`) — each rate
module a thin root (header contract + module + exports + include chain) over its
shard dir: semantic shards (one per
kernel/chain/scenario family; the 2026-11-01 stage-b concatenation constraint
retired 2026-11-05, golden suites are the gate). Neither family root includes
the other anymore: photolysis rides the preloaded shared core, and sessions
needing both families (the webapp worker) include both roots beside one preload
and merge the handler tables at dict level (`merge(wrf_chem_handlers(),
geos_chem_gas_handlers())`);
`drivers/` — wrf_box.jl / het_box.jl / het_row_dump.jl / flux_audit.jl; `test/` —
the 6 golden suites (srun; see each file header); `fixtures/` — hand-authored het
fixture YAMLs;
`data/` — species_crosswalk.csv, xinit_defaults.json, photolysis tables;
`output/` — run artifacts (data/ = box_states CSVs + logs, figs/ = figures + QA,
both untracked).

## Pipeline

```
WRF-Chem KPP (.def) --converter + wrf_preprocess-->  mechanisms/wrf_chem_v4.8.0/<name>.yaml
                                                              |
        scripts/tuv_photolysis.py (TUV-x via musica) -> julia_runner/data/photolysis_j.csv
                                                              |
                              julia_runner/drivers/wrf_box.jl  <-------------+
                        (load_mechanism + WRF_Chem handlers, Rodas5P box run)
```

```
python scripts/tuv_photolysis.py                 # TUV-x J table (SZA 30°, July ESD)
julia --project=<ChemMechSim> julia_runner/drivers/wrf_box.jl <mech> [days] [solver]
python tools/plot_wrf_box.py                   # six-panel figure + QA artifacts
```

`--project` must point at the ChemMechSim package itself (its bundled examples
environment is incomplete).

## Photolysis forcing: provenance and figure

Every J table ships with a **solar sidecar** written at generation time —
`julia_runner/data/photolysis_solar.csv` (frozen) / `julia_runner/data/photolysis_solar_diurnal.csv`
(diurnal), schema `t_s,apparent_zenith_deg,earth_sun_distance_au` — persisting
the pvlib solar geometry that actually drove TUV-x. Downstream figures read
the sidecar instead of recomputing pvlib, so they show exactly the inputs that
made the J values (immune to pvlib-version or algorithm drift), and table +
sidecar regenerate byte-identically:

```
python scripts/tuv_photolysis.py --diurnal        # hourly 4-d table + sidecar (pvlib-driven)
python tools/plot_photolysis_diurnal.py [--linear]   # 3x5 forcing figure + QA (no pvlib)
```

The figure: row 1 = the two drivers (apparent zenith with the 90° day/night
threshold, Earth-Sun distance ≈ 1.0166 AU near aphelion, varying 0.006% over
the 4 days) plus the envelope of all 42 channels; rows 2–5 = twelve key
channels drawn as the box driver actually integrates them (open circles =
hourly TUV-x nodes, line = the 60 s linear interpolation of commit 0afe1c1).
Facts encoded rather than hidden: 9 of the 42 channel names are duplicate WRF
spellings of the same TUV-x reaction (identical columns), and the effectively
off channels Pj_n2o (~3e-25 s⁻¹) and Pj_fmcl (pinned to zero, no TUV-x
channel) ride the log floor of the envelope panel. `--linear` is the
mandatory companion with linear J axes.

## MCM isoprene hosted on the TUV-x table

MCM v3.3.1 isoprene (615 species / 1981 reactions) as the 31st mechanism —
the near-explicit reference the thirty lumped WRF families are judged against.
Its 308 `zenith-angle-photolysis` rows (MCM's own law J = l·cos(Z)^m·exp(−n/cos(Z)))
are rewritten as `wrf-photolysis` rows drawing from the same TUV-x diurnal
table as every WRF mechanism — identical forcing, so differences in the
figures are mechanism, not photolysis. Initial conditions match as well —
the `X_INIT` entry seeds the WRF set including the 1.0-ppb HCHO every WRF
mechanism carries. The species, phases, and the other
1673 reactions pass through byte-for-byte. The 308 rows collapse to 48
distinct (l, m, n) classes resolved in tiers:

| tier | classes | reactions | rule |
|---|---|---|---|
| 1 anchor | 20 | 170 | row's (reactant, products) has an exact TUV-x channel; scale 1.0 |
| 2 (m,n)-ratio | 10 | 24 | shares (m, n) with an anchor class → its channel, scale = l/l_anchor (exact algebra; e.g. HPALD on Pj_macr at 256.41) |
| 3 LSQ fit | 18 | 114 | curated proxy channel, daylight least-squares scale on the diurnal table |

```
python scripts/mcm_tuvx_photolysis.py        # byte-reproducible (fixed order, repr floats, no timestamps)
srun -c 8 --mem=16G julia --threads 8 --project=<ChemMechSim> julia_runner/drivers/wrf_box.jl mcm_isoprene_tuvx 4 rodas5p diurnal
```

Measured: lowering 30.4 s (peak 1.35 GiB), solve 157.8 s — Rodas5P, no fbdf
fallback needed. States: 577-row
`julia_runner/output/data/mcm_isoprene_tuvx/box_states_diurnal.csv`. Every class's
assignment — (l, m, n), reaction count, tier, channel, scale, method, noon
ratio, max relative residual — is pinned in
`julia_runner/output/data/mcm_isoprene_tuvx/photolysis_mapping_audit.csv` (written with the
mechanism; the 170/24/114 coverage above recomputes from it).

Figures (each ships its `--linear` companion):

- fig ①: `python tools/plot_wrf_box_diurnal_species.py` — MCM as the 31st
  reference trace (dashed black) over the 30 family-coloured mechanisms;
  since the GEOS-Chem freeze the same figure also carries the 32nd
  dash-dot reference (see the next section).
- fig ②: `python tools/plot_mcm_vs_wrf.py` — per-concept daylight ratio grid
  against the MCM reference + `julia_runner/output/figs/figure_mcm_vs_wrf_bias.csv`
  (30 mechanisms × 15 concepts = 450 rows; 24 blanks where the crosswalk has
  no mapping).

Honest caveats: tier 2 is exact only in the l-ratio — the TUV-x channel's
cross-section shape is not MCM's cz^m zenith law, so the diurnal shape carries
a residual (the audit's max_rel_resid column); GLYOX molecular channels are
fitted on Pj_gly, the radical-channel proxy; the mixed ×22 nitrate/ROOH class
is MCM's own (l,m,n) granularity — 22 distinct reactions share one l,m,n —
not a converter artifact; the NO3 anchors follow the TUV-x channel labels,
Pj_no3o = NO2 + O(3P) and Pj_no3o2 = NO + O2 (corrected during review).

## GEOS-Chem fullchem hosted on the TUV-x table

GEOS-Chem v14.5.0 fullchem gas-phase (357 species / 965 reactions) as the
32nd mechanism — the operational-scale reference next to MCM's near-explicit
one. Source: `origin_mechanisms/geoschem_14.5.0/fullchem_gas.kpp` (gas-only
extract), converted through the standard pipeline in the **chemmechsim
engine dialect** (`--engine chemmechsim`: species-on-both-sides rows stay
verbatim — ChemMechSim's rate law runs over reactant coefficients and its
ODE over net products-minus-reactants, so GEOS-Chem's fractional-recycle
rows `ICNOO + NO => 0.67 ICNOO + ...` keep their net stoichiometry exactly).
All 177 `PHOTOL(N)` rows are hosted as `wrf-photolysis` rows drawing from
the 168-channel geoschem TUV-x table (mapping tiers over
`geoschem_tuvx_mapping.GC_TUVX_MAP`, reference CLOUD_J v2025-01
`FJX_j2j.dat`) — same driver, same urban scenario, same 40N/0E solar
geometry as the thirty WRF runs.

```
python scripts/geoschem_tuvx_photolysis.py     # byte-reproducible freeze
srun -c 4 --mem=8G julia --project=<ChemMechSim> julia_runner/drivers/wrf_box.jl geoschem_fullchem_tuvx 4 rodas5p diurnal
python tools/audit_geoschem_n_ledger.py      # nitrogen-conservation gate
```

Measured: 4-day diurnal box 93.5 s. The N ledger gates the closed box at
±5 ppb-N absolute (GEOS-Chem's own L* diagnostic trackers double-count ~1
ppb-N by design; the measured drift is +0.95 ppb-N, 96% of it LISOPNO3 —
PASS). Species names resolve through the crosswalk with GEOS-Chem's naming
pinned in `GC_TUVX_ROWS`: formaldehyde `CH2O`, HONO `HNO2`, methanol `MOH`;
the gas-only extract carries no NH3.

Figures (each ships its `--linear` companion):

- fig ①: `python tools/plot_wrf_box_diurnal_species.py` — GEOS-Chem as
  the dash-dot black reference (MCM stays dashed) over the 30
  family-coloured mechanisms.
- fig ②: `python tools/plot_gc_vs_wrf.py` — per-concept daylight ratio
  grid against the GEOS-Chem reference +
  `julia_runner/output/figs/figure_gc_vs_wrf_bias.csv` (30 × 15 = 450 rows, 24
  crosswalk blanks). Headline daylight means: CO 0.99–1.11 (tightest),
  O3 0.58–1.18, OH 0.40–0.98 (all at-or-below GC), ISOP 1.9–6.5 — the WRF
  lumps keep isoprene much longer than GC's near-explicit oxidation.

Honest caveats: the photolysis mapping is tiered (anchor / j2j-scaled /
curated-proxy), so individual J values carry tier-dependent residuals — the
mapping audit CSV pins each row's channel, scale and method; heterogeneous
chemistry is out of scope for this freeze (the full mechanism has 113
heterogeneous/aqueous rows that the gas-only extract drops); the box runs
the identical WRF urban initial-condition set, which is not a
GEOS-Chem-standard scenario. In fig ② the PAN panel's RADM2-family daylight
means reach ~177× — a small-denominator effect, not a spike artifact: GC's
PAN reservoir tops at ~0.2 ppb in this scenario, 7x below even cb05's (the
next-tightest family, on 4-day means), so ratio panels against it amplify
real but modest reservoir differences; the panel axes range on the
2nd/98th percentiles so transition-edge outliers clip at the axis instead
of stretching it.

## 定容气箱的体积和单位

已有调用可继续用摩尔分数构造初值。`build_u0` 返回 mol/m³，`solve_run` 的 `u0`、`abstol`、`BoxResult.u` 和状态 CSV 也沿用 mol/m³。不要在调用前乘体积。标量绝对容差作用于每个物种，向量按 `box.gas.names` 排列。相对容差保持无量纲。

用 `volume` 指定气箱体积，单位为 m³。宿主将气相体积和参考体积设为相同值。下例建立 2 L 的 Fullchem 气箱。两种后端以及气相入口 `BoxCore.load_and_lower` 都接受此关键字。

```julia
run = GI.load_box(path; backend=:interfaces, volume=0.002)
box = run.box
u0, dropped = BoxCore.build_u0(box, xinit, c_air)
i = box.gas.index["O3"]
```

省略体积时，气箱以 1 m³ 归一化，`box.gas.normalized` 为真。此时箱内的 mol 只代表归一化体积。旧核心在定容路径积分浓度，`box.gas.unit` 为 `:mol_m3`。提供 `ChemMechSim.state_layout` 的核心按物理身份给出实际槽位，单位为 `:mol`。例如 2 L 箱内的 50 mol/m³ 对应 0.1 mol。此接口仅适用于定容、等温、只有气体槽位的箱体。

自定义回调可用 `box.gas(integrator.u, i)` 读取 mol/m³，用 `BoxCore.raw_state(box.gas, c)` 取得该浓度对应的原始写入值。GEOS 的场景回调接收 molecule/cm³，换算因子沿用 `State.ODE_X`。传给 `GI.source_diagnostics` 的状态是 `BoxResult.u` 的浓度行。各通道积分和离散扣量均为 mol/m³。

在仓库根目录分别检查两种后端。测试使用实际 Fullchem R1，在 1 L、2 L、1 m³ 下读取原始槽位、容差和刷新浓度，比较库存扣减与插值积分。

```sh
for backend in legacy interfaces; do
    julia --startup-file=no --project="$CMS" julia_runner/test/test_box_units.jl --backend "$backend" || exit 1
done
```

## Run fullchem interface chemistry

Use a ChemMechSim checkout with `ChemMechSim.Interfaces` and gas reaction
replacement support. From the repository root, run a day of diurnal chemistry
with prescribed aerosols, or four days with finite sea-salt reservoirs.

```sh
CMS=/path/to/ChemMechSim.jl
export JULIA_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
julia --project="$CMS" julia_runner/drivers/het_box.jl \
    geoschem_fullchem_het_1480 1 rodas5p diurnal het
julia --project="$CMS" julia_runner/drivers/het_box.jl \
    geoschem_fullchem_het_1480_unstripped 4 rodas5p diurnal deplete
```

The two pinned 14.8.0 fullchem files default to `--backend interfaces`.
Both transfer all 123 heterogeneous channels. The other 966 reactions,
including photolysis, keep their original indices and kinetics. The new
runner writes to `julia_runner/output/interfaces/<mechanism>/`. Append
`--backend legacy` to reproduce the earlier path and its `output/data/`
destination. For a separate 14.8.0 timeline export, use
`--export-scenario <directory>` in `het` or `so2mp` mode.

The [freeze check](src/GEOS_Chem/interfaces/freezes.jl) rejects changed
14.8.0 files under their original names. For a new freeze, review the
[source table](src/GEOS_Chem/interfaces/sources.tsv), SHA-256 digest and
[validation results](../docs/geos_interfaces_validation.md) before enabling it.
Fullchem 14.5.0 (`geoschem_fullchem_het`) still uses the original backend
by default. Pass `--backend interfaces` to try its 115 channels. The Hg test
uses a separate [Julia entry point](test/test_interface_hg.jl).
The [M1 to M4 regression runner](../docs/interface_regression.md) checks the
library and host together and writes Markdown and JSON reports.

For Julia callers, load BoxCore, Photolysis, GEOS_Chem_Gas and
[GEOS_Chem_Interfaces](src/GEOS_Chem/interfaces/GEOS_Chem_Interfaces.jl)
as in the [driver](drivers/het_box.jl). The interface path can run without
GEOS_Chem_Het. To select `:legacy` from Julia, load the old host first as in
[the comparison test](test/test_geos_interface_box.jl).

```julia
import .GEOS_Chem_Interfaces as GI
run = GI.load_box(path; backend=:interfaces)
scenario = GI.prescribed_scenario()
temperature = scenario.T
snapshots = Dict{Float64,Vector{GI.RowRate}}()
layer = GI.refresh_layer(run; scenario, temperature,
                         on_refresh=(t, rates) -> snapshots[t] = rates)
result = BoxCore.solve_run(run.box; u0, days=1, temperature, solver_name="rodas5p",
                           mode="diurnal", j_scale=1.0, jtable, het_layer=layer)
t = last(result.t)
d = GI.source_diagnostics(run, result.u[end,:], t, snapshots[t];
                          source_id=:R784_c1, temperature)
[(p.term_id, p.id, p.gamma, p.frequency) for p in d.parts]
```

Supply `path`, the SI initial state `u0` and the matching photolysis table
`jtable`. For production runs retain only the snapshots needed for diagnostics.
For each sample use the last snapshot at or before its time. The host sets
coefficients at time zero and every 60 s. The solver evaluates mass action
against its live state. `d.parts` gives contributions before any row limit.
`d.R` gives the applied progress and `d.νR` the signed species sources, both
in mol/m³/s. R784 consumes half a mole of external water per mole of NO₂.
In `deplete` mode, use a state-dependent scenario for stripped baths.
For zero uptake, pass `disabled=true` to `load_box` and omit the layer.
The CLI retains `zero` as the default scenario.

## GEOS-Chem heterogeneous uptake (`gc-het-uptake`)

`GEOS_Chem_Het.jl` extends the same standalone-module pattern to the first
heterogeneous family: the 62 `gc-het-uptake` rows of fullchem (HO2/O3/NO3/N2O5/
halogen uptake on dust–sulfate–BC–OC–seasalt–cloud). The mechanism physics
lives in the YAML, not the runtime — commit 7926112's hand-authored lookup
table (`parsers/rate_registry/het_uptake.py`) emits per-row `het-params`
(surfaces, gammas, gates, kernel terms), mirroring the decision that these
parameters are too few to warrant a Fortran-body extractor. The Julia side
reduces to **4 kernels** plus reference-γ helpers:

| kernel | Fortran | covers |
|---|---|---|
| `ars_l1k` | `Ars_L1k` (rateLawUtilFuncs.F90:77) | resistor-model uptake on area/radius/γ |
| `cloud_het` | `CloudHet` (:142) | in-cloud branching (aLiq/CldFr, coth resistance split) |
| `gam_no3` / `gam_o3_br` / `gam_epox` | `Gam_NO3`/`Gamma_O3_Br`/`EpoxUptkGamma` | reactive uptake γ recomputed from aerosol water/ions |
| `n2o5_inorgorg` | `N2O5_InorgOrg` (:2699) | coated-core N2O5 hydrolysis + ClNO2 yield |

`kIIR1Ltd` second-order saturation is a `second-order:` schema flag on
`ars_l1k`, not a fifth kernel. Environmental state arrives via the `HetScenario`
kwdef struct (T, NUMDEN, RELHUM, SUNCOS, CldFr/ClearFr, per-bin area/radius/
water/volume, halide concentrations, pH proxies …, plus `educt_conc` — see
option B below) — gates (`troposphere`, `stratosphere`, `rh>=35`) zero rows
outside their regime.  Fixture: `geos_het_uptake_fixture.yaml` — the 62 rows
from a full-conversion run (post option-B strip) plus the loader-required
top-level species section.

**Direction A step 2 (2026-10-31, option B): the rate law lives in the RHS.**
`GEOS_Chem_Het.jl` extends `ChemMechSim.symbolic_rate(kin::GEOS_Chem_HetUptake, rx,
ctx)` — the same seam the gc-* gas laws use — so lowering mints **named
default-0 scenario parameters** (119 incl. T, replacing the former one
opaque `k_{j}_A` per row): the `ars_l1k` resistor over `het_xArea_i` /
`het_xRadi_i` / `het_NUMDEN` / γ in the RHS, smooth γ forms (const/T/T²)
inline, branchy/reactive γ + whole cloud terms + the N2O5 reactor's
γ/Rp/SA/yield resolved per refresh tick into per-row `k_{j}_*` parameters.
Option B: the 10 `second-order` educts (SALACL, SALCCL, HCl, HBr, BrSALA,
BrSALC, H2O×2) left the EQUATIONS at freeze time
(`strip_second_order_educts` in the freeze script; census pins the count)
and are prescribed `HetScenario.educt_conc` concentrations — those rows
lower as `k_{j}_K1 · mass_action`, the kIIR1Ltd fold (guards included)
resolving per tick into `k_{j}_K1`.  Every minted parameter defaulting 0
makes a layerless box **structurally zero-perturbation** (γ=0 → area/Inf=0,
the float semantics of the Fortran γ<1e-30 guard); minting a shared name
twice yields the same parameter, so one knob per scenario input.  The
scenario's T must equal the box temperature (the resistor reads ctx.T —
`needs_T(::GEOS_Chem_HetUptake) = true`).

**Gap 2 (driver wiring, 2026-10-31; step 1 same day: the protocol moved
into the law module).** The minted parameters are driven per step by the
**law-owned refresh layer**:
`GEOS_Chem_Het.geos_chem_het_layer(lb; scenario, dt = 60.0)` builds an
`(init, cb, tstops)` triple that `BoxCore.solve_run`'s `het_layer` kwarg
applies mechanically (absent → parameters keep 0 and the solve path is
identical to the gas-only freeze; BoxCore never imports the law module).
Every parameter is applied once at **t=0** from `u0` — the
`DiscreteCallback` first fires at the END of the first grid step, so without
the explicit t=0 pass the first interval would run at all-zero, a one-step
decay lag — then refreshed on the dt grid from `_row_plan(kin, j)`, the
SAME walk `symbolic_rate` minted from (a name missing from the system
errors loudly; the decomposition testset pins value agreement), with `c`
holding the state concentrations [molec/cm³] of the species the kernels
read (O3, NIT/SALACL, NITs/SALCCL, each row's mw-species — derived from the
loaded laws by `geos_chem_het_c_species`, no name guessing); between ticks the
values are zero-order-held.  `scenario` may be a scenario object (constant)
or a **Function `t -> scenario`** — time-interpolated, evaluated at t=0 and
once per tick (step 3).  The driven mechanism is the frozen
`geoschem_fullchem_het.yaml` (gas 965 + the 62 uptake rows, 10 of them
educt-stripped;
`scripts/geoschem_het_freeze.py` drops the 53 het rows whose families have
no Julia runtime yet):

```
srun -c 8 --mem=16G julia --threads 8 --project=<ChemMechSim> \
  julia_runner/drivers/het_box.jl geoschem_fullchem_het 4 rodas5p diurnal [zero|het|so2mp|state]
```

`zero` = the zero-perturbation regression (key species ≤2.2e-4 vs the gas
freeze over 4 days — solver-tolerance level); `het` = the prescribed
scenario, **time-interpolated**: SUNCOS from the TUV-x solar sidecar —
`BoxCore.load_solar` returns a `t -> suncos` closure interpolating the
hourly nodes exactly like the diurnal J callback, so the scenario shares
the photolysis's own sun (frozen mode: the frozen table's noon value) —
and RELHUM on a diurnal shape (mean 60 %, amplitude 30 %, pre-dawn max
04:00 / afternoon min 16:00, crossing CRITRH=35 for ≈2.4 h around the
min → the 26 rh≥35-gated rows shut off on dry afternoons, the rh-step γ
row flips at 50 %).  T and NUMDEN stay constant, matching the box's
fixed-T/fixed-P kinetic convention; the `state` mode below is the Gap-3
answer — it sources cloud water/pH/metals from the box state itself.

**Gap 3 (2026-11-03): `state` mode — the SET_SO2 state-derivation chain in
the scenario seam.**  `src/GEOS_Chem/state/{met,ions,hplus,halides,so2_chain}.jl`
(pure functions, one shard per SET_SO2 segment family; the exported capstone
`statechain(sc, c)::HetScenario` rides the chain tail in so2_chain.jl)
transcribes the derivation
map of `docs/kpp_box_phase2_het_derivation_chain.md` §3 — in-cloud LWC
(`max(0, QL·AIRDEN)·1e-3/FC`, AIRDEN from NUMDEN via AVO = 6.022140857e23
and AIRMW_GEOS = 28.9644), the ten ion-balance inputs, Mn/Fe metals
(Fe 3.5 % of dust, Mn = Fe/50, the day/night Fe(III) split), and the
GET_HPLUS cloud-pH Newton (SCF:1658-1876 over its own k/dk equilibrium
family :1890-3114 + CaCO3_PRECIP :3129-3179 — a constant set deliberately
NEVER unified with kcld.jl's AQCHEM_SO2 one; the Fortran carries two).
`state` plugs it into the refresh layer's 2-arg scenario form
(`scenario_applier`): base = the prescribed scenario + the so2mp
gamma_SO2_* literals + `QL = 1e-6` kg/kg, `scenario = (t, c) ->
statechain(base_at(t), c)` — LWC/phCloud/MnII/FeIII/KaqHMS/KaqHMS2 derive
per 60 s tick from the live box state [molec/cm³]; on SET_SO2 gate-OFF,
phCloud/MnII/FeIII fall back to the base literals (the Fortran's
previous-tick isomorphism) while LWC keeps the derived value — a dry
QL≈0 drives it ≤1e-20, closing `_kcl_chain`'s consumer gate → K_CLD
structural zero, faithful to the Fortran's entry zeroing (SCF:1006-1034).
Chain-only tracers (DSTbin1-7, NH3/NH4,
SALA/SALC, pFe) ride `HetScenario.chain_conc`, merged UNDER the live
state dict (state wins, missing key → 0); SALACL/SALCCL stay prescribed
(`educt_conc`, option B); HCl is a state read.  t=0 oracle vs the
real-Fortran archive (`kpp_reference_box/output/host_t0_rates.csv`):
K_CLD(1..5) rel ≤ 2.4e-8 (gate 1e-5), K_CLD(6) rel 0.0 bit-exact,
KaqHMS/KaqHMS2 rel 0.0 — derived 3.5325e-11 / 1.0733e-25, i.e. 10191× /
10062× below the so2mp literals (3.6e-7 / 1.08e-21): those assume aerosol
pH 4, while the KPP box closure never fills AteAeropH → h_a = 1 mol/L —
both values correct in their own frames (artifact-true vs assumed-pH4;
so2mp stays frozen, real aerosol pH is Gap 4).  Run
`... het_box.jl geoschem_fullchem_het_1480 4 rodas5p diurnal state` →
`box_states_diurnal_state.csv`; the 4-day comparison (state as a third
trace beside het and KPP) is `python tools/plot_kpp_vs_chemmechsim.py
--gap3` (+ `--linear`).  Known limitation: `--export-scenario` + `state`
is unsupported — rejected at startup by an args guard (clean usage error,
no half-written export files); `zero`/`het`/`so2mp` are unchanged.  The
statechain suite
`test/test_statechain.jl` (seam / met+ions / metals / k-dk / Newton /
L2 t=0 oracle / the (t,c) c-dict pin) runs under the same `srun` pattern.

```
srun -c 8 --mem=16G julia --threads 8 --project=<ChemMechSim> julia_runner/test/test_geos_het_rates.jl
```

The test recomputes all 30 uptake functions against independent re-transcriptions
of the Fortran bodies (the kernel-γ and N2O5 paths the Python suite defers)
across 4 scenario states — the 10 second-order references fold the same
prescribed educt — sweeps all 62 rows for finiteness, lowers the
fixture through the real `load_mechanism` handler path (param census: all
default 0, no `k_{j}_A`, name-identity sharing), pins the **decomposition
invariant** (substituting the plan's refreshed values into `symbolic_rate`'s
expression reproduces `geos_chem_het_k`, all 62 rows × 4 states, rtol 1e-12), and
drives the 2-row analytic fixture (`het_analytic_fixture.yaml`: R781 HO2 +
R789 N2O5=>ClNO2+HNO3, both order 1 after option B, verbatim from the
freeze) through the full BoxCore callback stack — zero mode frozen exactly,
het mode matching the zero-order-hold reference to 6.5e-8 (the t=0
application above is what this pins: without it every point sits one grid
step off).



The committed YAMLs are regenerated with three changes over the 2026-10-24
generation:

- **No fixed-air species.** WRF's `M`/`AIR` is gone: carrier rows carry real
  O2/N2 mass action (folds absorbed — exact vs the WRF integrator when the
  fold is explicit), bath rows promote to native Cantera `three-body` with the
  standard carrier set as the bath (`[M]eff = [N2]+[O2]+[H2O]`,
  efficiencies 1/1/1, default 0). `X_INIT` supplies the carriers as mole
  fractions 0.779 / 0.209 / 0.012 (sums to 1.000 = the old fixed `[AIR]`).
- **Reaction ids.** Every reaction carries `id: R<NNN>` from the source `.eqn`
  statement tag (`note:` holds the normalized `{NN:TAG}`); multi-channel
  splits get `-a`/`-b` suffixes. Cross-mechanism comparisons cite these ids.
- **`:kinetic` mode, no thermo.** Generated with the converter's
  `--no-species-thermo` flag: the box runs fixed T/P kinetics (T is a
  parameter, no EOS, no entropies) — mechanism comparison never needed the
  thermo anyway.

2026-10-29 re-freeze (fourth change): all thirty regenerated with
`--engine chemmechsim` — the writer's catalyst→three-body workaround is
bypassed entirely, so every species-on-both-sides row (218 asymmetric
recycle + 252 true catalysts) stays verbatim. The Batch7/8 freeze's
conversions of the 218 asymmetric rows corrupted net stoichiometry (rate
kept its dependence via the efficiency carrier, the missing 0.33- fractional
sink did not) — boxes moved by up to 98% (NO radm2), 45% (HO2 saprc99),
15% (O3 saprc99); the equivalence audit vs cantera-dialect regens confirmed
the dialect switch itself is a numerical no-op (18/25 bit-identical, rest
≤0.0027%).

`species_crosswalk.csv` (concept,mech,species) is the single analysis-side
alias table: it maps cross-mechanism concepts (OH, HCHO, the isoprene PARENT
— RACM `ISO`/CRI `C5H8`/SAPRC `ISOPRENE`, never RACM's `ISOP` peroxy adduct)
to each mechanism's actual species name. The figure scripts resolve panels
through it, and wrf_box.jl refuses to run when it names a species the loaded
YAML lacks. Regenerate after re-converting:

```
python3 scripts/gen_species_crosswalk.py
```

## Mechanisms (converted 2026-10-24; all convert 100%)

| file | species/reactions | special rate families exercised |
|---|---|---|
| nmhc9.yaml | 62 / 151 | wrf-troe-fc (RJPL/RJPLEQ), wrf-dransfield (TROE2), wrf-ho2ho2-h2o, wrf-ep2 (RHNO3), wrf-ep3 (wrfh2o), wrf-photolysis (min-cap), sigmoid-branching |
| cbmz_bb.yaml | 61 / 137 | wrf-peroxy (10×10 RO2 matrix), wrf-troe-fc (TROEMS/TROEEMS), wrf-ep2/ep3 (RK_*) |
| racm.yaml | 78 / 240 | wrf-k46, wrf-troe-fc (TROE/TROEE), wrf-photolysis |
| mozart_mosaic_4bin.yaml | 141 / 292 | wrf-keff (NOx branching), wrf-usr9 (1/[H2O]), JPL_TROE, wrf-ep2/ep3 |
| mozart_mosaic_4bin_aq.yaml | 145 / 386 | wrf-vbs-yield (Murphy–Pandis tables), wrf-usr9 |
| saprc99_mosaic_4bin_vbs2.yaml | 105 / 250 | wrf-keff/keff2, wrf-troe-fc (FALL), wrf-ep2/ep3 |

## Rate-law families (exact, verified against the WRF Fortran)

| YAML `type:` | Fortran source | notes |
|---|---|---|
| `wrf-troe-fc` | RJPL, RALKE, TROE, TROEE, TROEMS, TROEEMS, JPL_TROE, FALL, F2, usr23, usr24 | fixed-Fc broadening F = Fc^(1/(1+(log10 Pr/N)²)); Pr/bcrit floored at 1e-30 against solver overshoot |
| `wrf-dransfield` | TROE2 | Dransfield 1999 real-Troe |
| `wrf-ep2` / `wrf-ep3` | EP2/EP3 family | bath = total air or a named species (H2O) |
| `wrf-peroxy` | peroxy() | 10-species RO2 matrix row |
| `wrf-keff`/`wrf-keff2`/`wrf-vbs-yield` | Keff/Keff2/vbs_yield | NUME/DEN branch weight read from the state |
| `wrf-usr9` | usr9 | **needs [H2O]**: (ko + kinf·M)·(1/[H2O] + fc·e^(−2200/T)) |
| `wrf-ho2ho2-h2o` | RHO2HO2 | **needs [H2O]**: (rx1 + rx2·M)(1 + rx3·[H2O]) |
| `wrf-k46` | k46 | T-only rational Arrhenius |
| `wrf-photolysis` | j(Pj_*) | J from `photolysis_j.csv` (TUV-x); scales + min-cap applied by the driver |

External-environment inputs the driver supplies: `T` (parameter), the
`N2`/`O2`/`H2O` carrier states (Batch8 — the bath of every promoted three-body
row), the TUV-x J table, and mechanism-specific initial mixing ratios
(`X_INIT` in wrf_box.jl).

## Tests

`test_wrf_rate_types.jl` (this folder) — numeric formulas pinned against the WRF
Fortran bodies, YAML handler wiring, default-efficiency overrides, symbolic
lowering + simulation. Run:

```
julia --project=<ChemMechSim> julia_runner/test/test_wrf_rate_types.jl
```

`test_geos_rates.jl` — the GEOS-Chem gas-phase 6-class taxonomy recomputed
against `fullchem_RateLawFuncs.F90` (1328 golden comparisons), photolysis
tables, crosswalk. `test_geos_het_rates.jl` — the heterogeneous suite above.
Both run under the same `srun` pattern as the box driver.
