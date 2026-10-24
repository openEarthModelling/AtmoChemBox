# WRF-Chem mechanisms in ChemMechSim (standalone driver, this repository)

Box-model runs of WRF-Chem KPP mechanisms converted to Cantera YAML by this
repository's converter (`parsers/rate_registry/wrf.py` — the WRF rate-function
registry). The Julia side lives ENTIRELY in this folder and runs against an
**unmodified** ChemMechSim package: `WrfRates.jl` is a standalone extension module
(new rate-law types + methods on ChemMechSim's generic-function extension points,
plus two documented override channels: `rate_type_handlers` for the built-in
three-body/falloff parsers with `default-efficiency` support, and a same-signature
replacement of `_parse_terms` whose species-name regex gains `_` for WRF names like
`O1D_CB4`).

## Pipeline

```
WRF-Chem KPP (.def) --converter + wrf_preprocess-->  julia/mechanisms/<name>.yaml
                                                              |
        scripts/tuv_photolysis.py (TUV-x via musica) -> julia/photolysis_j.json
                                                              |
                              julia/wrf_box.jl  <-------------+
                        (load_mechanism + WrfRates handlers, Rodas5P box run)
```

```
python scripts/tuv_photolysis.py                 # TUV-x J table (SZA 30°, July ESD)
julia --project=<ChemMechSim> julia/wrf_box.jl <mech> [days] [solver]
python scripts/plot_wrf_box.py                   # six-panel figure + QA artifacts
```

`--project` must point at the ChemMechSim package itself (its bundled examples
environment is incomplete).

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
| `wrf-photolysis` | j(Pj_*) | J from `photolysis_j.json` (TUV-x); scales + min-cap applied by the driver |

External-environment inputs the driver supplies: `T` (parameter), `AIR`/`H2O`
(fixed-abundance states), the TUV-x J table, and mechanism-specific initial
mixing ratios (`X_INIT` in wrf_box.jl).

## Tests

`test_wrf_rate_types.jl` (this folder) — numeric formulas pinned against the WRF
Fortran bodies, YAML handler wiring, default-efficiency overrides, symbolic
lowering + simulation. Run:

```
julia --project=<ChemMechSim> julia/test_wrf_rate_types.jl
```
