> 注：本文档写作时使用重组前路径/模块名（2026-11-05 家族化重组之前的布局）

# Direction A step 2 — design note (2026-10-31; option B landed same day)

Step 1 landed in commit `0e2de70`: the refresh protocol (t=0 init, dt-grid
callback, c-species derivation) lives in the law module
(`GeosHetRates.geos_het_layer`), `BoxCore.solve_run` applies an
`(init, cb, tstops)` triple mechanically, and the 4-day fullchem_het run is
**byte-identical** (md5 `3bd9ef93…`).  Step 2 replaces the per-row
`k_{j}_A` parameter with the rate-law expression inside the RHS.

**Landed as option B (user decision, 2026-10-31):** the 10 second-order
educts (SALACL, SALCCL, HCl, HBr, BrSALA, BrSALC, H2O ×2 functions) left the
EQUATIONS at freeze time and became prescribed scenario concentrations
(`HetScenario.educt_conc`, molec/cm³) — GEOS-Chem's own box semantics, where
the aerosol/halide reservoir is external to the gas-phase ODE, never a
debited reactant.  This supersedes this note's original "10 rows keep the
kIIR1Ltd symbolic-over-cvar form" plan: dividing by a cvar inside the RHS is
un_guardable at trial steps (kII = kI/[educt] with the HET_MIN_LIFE floor
branching on the STATE gas concentration), and keeping the educt as a
state reactant while prescribing its rate contribution would drain the
zero-initialized tracers negative.  Options A (X_INIT depletion experiment)
and C (Gap 3 relaxation source) stay available later — only the scenario
boundary moves.

## The census (what step 2 covers, post-option-B)

| class | rows | k depends on c? | landed as |
|---|---|---|---|
| scenario-only, order 1 | 43 | no | ars_l1k resistor symbolic over named scenario params (smooth γ const/T/T2 inline) — branchy γ resolved per tick into params |
| reactive-γ, order 1 (gam-o3-br) | 5 | γ reads O3 | γ recomputed per tick from c(tick) (numeric kernel), resistor symbolic |
| γ-scenario-only reactive (gam-no3, epox) + branchy γ rows | 9 | no | γ resolved per tick (scenario-only branches), resistor symbolic |
| n2o5-inorgorg reactor | 4 | γ/Rp/SA/Y read NIT/SALACL(+s) | reactor resolved per tick into γ/rp/sa/y params, resistor + yield formula symbolic |
| second-order (kIIR1Ltd) | 10 | guards read both | `k_{j}_K1 · cvar[gas]` — the kIIR1Ltd fold (guards included) resolves per tick over the PRESCRIBED educt: k_K1 = kII(c_gas(tick), cE_scen, k1)·cE_scen |

Key structural facts, all verified against the frozen rows:

1. **Every branch condition in the γ forms and gates depends only on
   scenario fields** (SUNCOS, RELHUM, natSurface, SSA/SSC_is_*), so the
   branchy parts resolve NUMERICALLY at refresh time — no symbolic
   branching anywhere in the RHS.  The only state reads left are the
   per-tick γ/reactor/k_K1 evaluations on c(tick).
2. **All minted parameters default 0** — the zero-perturbation regression
   (no layer → no het chemistry) is structural: γ=0 → 2.749064e-4·srMw/
   (0·√T) = Inf → area/Inf = 0, exactly the float semantics of the
   Fortran γ<1e-30 guard.
3. **Shared scenario params by fixed names** (het_xArea_S, het_xRadi_S,
   het_NUMDEN, het_ClearFr, het_<field>, het_kheti_i): minting the same
   name twice yields the same parameter (Symbolics name identity, pinned by
   a test) — one knob per scenario input, 119 parameters total (incl. T)
   replacing the 62 opaque k values.
4. **One walk, two consumers**: `ChemMechSim.symbolic_rate(kin::GeosHetUptake,
   rx, ctx)` mints and builds the expression; `_row_plan(kin, j)` returns
   the same names with `(sc, c) -> value` refresh functions; the layer
   errors loudly on any name the system lacks, and the decomposition
   testset pins value agreement (substituted expression == `geos_het_k`)
   for all 62 rows × 4 states.
5. **`geos_het_k` returns s⁻¹ for every row now** (the effective
   first-order rate; second-order rows fold the prescribed educt), and the
   scenario's T must equal the box temperature (the resistor reads ctx.T).

## Implementation (all landed 2026-10-31)

1. `scripts/geoschem_het_freeze.py::strip_second_order_educts` — the 10
   rows' equations lose their educt token, `order: 2` → `order: 1`; census
   pins the rewrite count; the same pass (ind=0) rewrites
   `julia/geos_het_uptake_fixture.yaml`.
2. `julia/GeosHetRates.jl` — `HetScenario.educt_conc`; `geos_het_k` gate
   refactor + educt fold; paramspec/body/A-field deleted; `needs_T` = true;
   the `symbolic_rate` extension (`_term_expr` per term type, `_ars_sym`
   resistor twin, `_rp` minter); `_row_plan`/`_term_plan!` refresh walk;
   `geos_het_layer` rewritten to refresh minted names through `pindex`;
   `geos_het_c_species` drops the second-order state reads.
3. `julia/BoxCore.jl` — the het collection keeps `(j, kin, order)` only;
   the `k_{j}_A`/`hetsyms` contract is gone (the law owns its params).
4. Tests (`julia/test_geos_het_rates.jl`): the 10 second-order Fortran
   references fold the same prescribed educt; lowering smoke now pins
   default-0 params + T + no `k_*_A`; NEW decomposition testset; the
   driver-wiring ZOH testset re-referenced to the order-1 k_K1 semantics
   (R789 keeps its analytic exponential — the fold is a per-tick constant).
5. Validation: Julia het suite; 4-day fullchem_het runs (zero-mode must
   stay the zero-perturbation regression vs the gas freeze; het-mode
   changes where the 8 previously-dead rows come alive); pytest 655;
   `figure_geoschem_het_vs_gas{,_linear}` + the WRF species figure's third
   reference re-rendered.

## Explicitly out of scope (unchanged from direction A/B split)

- The 53 no-runtime het rows (halide/K_MT/K_CLD) — that is direction B
  (scenario→state algebra), not step 2.  [Update later the same day: the
  6 K_MT rows now have a runtime — see `het_three_families_design.md` §6.1;
  the drop count is 47, not 53.]
- Any ChemMechSim core change (the `symbolic_rate` extension protocol is
  the designed seam; the engine is shared by 30+ WRF mechanisms).
- n2o5-reactor / reactive-γ aerosol reads (NIT/SALACL/NITs/SALCCL from
  state) moving into the scenario — the reactor still reads c(tick); after
  option B those tracers are reaction-less and read as 0, exactly the
  flagship runs' pre-existing behavior.
- Options A (X_INIT depletion) and C (Gap 3 relaxation sources).
