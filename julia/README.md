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
        scripts/tuv_photolysis.py (TUV-x via musica) -> julia/photolysis_j.csv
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

## Photolysis forcing: provenance and figure

Every J table ships with a **solar sidecar** written at generation time —
`julia/photolysis_solar.csv` (frozen) / `julia/photolysis_solar_diurnal.csv`
(diurnal), schema `t_s,apparent_zenith_deg,earth_sun_distance_au` — persisting
the pvlib solar geometry that actually drove TUV-x. Downstream figures read
the sidecar instead of recomputing pvlib, so they show exactly the inputs that
made the J values (immune to pvlib-version or algorithm drift), and table +
sidecar regenerate byte-identically:

```
python scripts/tuv_photolysis.py --diurnal        # hourly 4-d table + sidecar (pvlib-driven)
python scripts/plot_photolysis_diurnal.py [--linear]   # 3x5 forcing figure + QA (no pvlib)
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
srun -c 8 --mem=16G julia --threads 8 --project=/home/zhangfan/Project/20260529_ChemSim/ChemMechSim.jl julia/wrf_box.jl mcm_isoprene_tuvx 4 rodas5p diurnal
```

Measured: lowering 30.4 s (peak 1.35 GiB), solve 157.8 s — Rodas5P, no fbdf
fallback needed. States: 577-row
`julia/output/mcm_isoprene_tuvx/box_states_diurnal.csv`. Every class's
assignment — (l, m, n), reaction count, tier, channel, scale, method, noon
ratio, max relative residual — is pinned in
`julia/output/mcm_isoprene_tuvx/photolysis_mapping_audit.csv` (written with the
mechanism; the 170/24/114 coverage above recomputes from it).

Figures (each ships its `--linear` companion):

- fig ①: `python scripts/plot_wrf_box_diurnal_species.py` — MCM as the 31st
  reference trace (dashed black) over the 30 family-coloured mechanisms.
- fig ②: `python scripts/plot_mcm_vs_wrf.py` — per-concept daylight ratio grid
  against the MCM reference + `julia/output/figure_mcm_vs_wrf_bias.csv`
  (30 mechanisms × 15 concepts = 450 rows; 24 blanks where the crosswalk has
  no mapping).

Honest caveats: tier 2 is exact only in the l-ratio — the TUV-x channel's
cross-section shape is not MCM's cz^m zenith law, so the diurnal shape carries
a residual (the audit's max_rel_resid column); GLYOX molecular channels are
fitted on Pj_gly, the radical-channel proxy; the mixed ×22 nitrate/ROOH class
is MCM's own (l,m,n) granularity — 22 distinct reactions share one l,m,n —
not a converter artifact; the NO3 anchors follow the TUV-x channel labels,
Pj_no3o = NO2 + O(3P) and Pj_no3o2 = NO + O2 (corrected during review).

## Batch8 semantics (AIR dereference, ids, kinetic mode)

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
julia --project=<ChemMechSim> julia/test_wrf_rate_types.jl
```
