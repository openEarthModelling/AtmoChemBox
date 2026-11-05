# origin_mechanisms/ — vendored upstream KPP sources & conversion index

This directory holds **read-only, provenance-verified copies of every upstream
KPP source this repo converts**. It is the input side of the conversion; the
outputs are the converted YAMLs in top-level `mechanisms/`. This file is the
**conversion source-of-truth index**: for every mechanism it pins the origin
files, the upstream source (URL + tag/commit), the copy date, the md5
verification status, the conversion command, and the output YAML.

Per-family deep provenance (per-file md5 tables, fetch/verify method,
deviations) lives in each family's `NOTES.md` — this index only cross-references it.

| family dir | upstream | verification |
|---|---|---|
| `geoschem_14.5.0/` | GEOS-Chem fullchem (GitHub) | `geoschem_14.5.0/NOTES.md` + `geoschem_14.5.0/README.md` |
| `geoschem_14.8.0/` | GEOS-Chem fullchem 14.8.0 (GitHub tag) | `geoschem_14.8.0/NOTES.md` |
| `wrf_chem_v4.8.0/` | WRF-Chem mechanisms (GitHub) | `wrf_chem_v4.8.0/NOTES.md` |
| `mcm_v3.3.1/` | Master Chemical Mechanism (website export) | `mcm_v3.3.1/NOTES.md` |

All copies made **2026-11-01**. Regenerate and gate every output with one
command — `bash scripts/convert_all.sh` (family order WRF → GEOS-Chem → MCM;
each family script gates its own outputs and the first failure aborts with
committed files untouched).

---

## GEOS-Chem fullchem — `origin_mechanisms/geoschem_14.5.0/`

Upstream repo: https://github.com/geoschem/geos-chem (mechanism files under
`KPP/fullchem/`, species database under `run/shared/species_database.yml`).
Content is a **14.5.0-dev snapshot**: 9/10 upstream-copied files byte-identical
to `main` @ `fa0c2354f1` (2025-04-09); `species_database.yml` byte-identical to
release tag **14.5.0** (2024-11-08). Full per-file md5 verdict table:
`geoschem_14.5.0/README.md`.

| mechanism | origin files (relative to repo root) | upstream source | copied | md5 status | conversion command | output YAML |
|---|---|---|---|---|---|---|
| fullchem | `origin_mechanisms/geoschem_14.5.0/fullchem.eqn` (+ rate laws `fullchem_RateLawFuncs.F90`; upstream root `fullchem.kpp` also vendored) | geoschem/geos-chem `KPP/fullchem/`, 14.5.0-dev (`main` @ fa0c2354f1; fullchem.eqn MATCH both tag 14.5.0 and main) | 2026-11-01 | vendored-vs-upstream: see per-file table in `geoschem_14.5.0/README.md` | `bash scripts/convert_geoschem.sh` (step 2: `scripts/geoschem_het_freeze.py`, self-gated — prints `byte-reproducible: OK`) | `mechanisms/geoschem_14.5.0/geoschem_fullchem_het.yaml` (1080 rows: gas 965 + het 115; webapp-hidden) |
| fullchem_gas | `origin_mechanisms/geoschem_14.5.0/fullchem_gas.kpp` + `fullchem_gas.eqn` (both **DERIVED in-repo** from `fullchem.eqn` by `scripts/extract_gas_phase.py`; no upstream counterpart) | derived from geoschem/geos-chem `KPP/fullchem/fullchem.eqn` | 2026-11-01 | derived; extract is byte-gated against the committed copy by the script itself | `bash scripts/convert_geoschem.sh` (step 1 gates the extract, step 3 backup-gates `scripts/geoschem_tuvx_photolysis.py`) | `mechanisms/geoschem_14.5.0/geoschem_fullchem_tuvx.yaml` + 4 TUV-x tables `julia_runner/data/photolysis_{j,solar}{,_diurnal}_geoschem.csv` |

Output pins (re-frozen 2026-11-02 with the `--keep-comments` layers riding the
in-process freeze path — boxed banners + `//` provenance + trailing references
into reaction `note` fields, the fullchem.eqn DESCRIPTION/FILE HISTORY header
into the het twins' descriptions, hosted photo rows merging KPP note + TUV-x
channel provenance; every rate row verified byte-identical to the flag-off
freeze by a comment-stripped byte-compare, all 4 TUV-x tables unchanged):
`mechanisms/geoschem_14.5.0/geoschem_fullchem_het.yaml` md5 `aa7e8196c5b8f34fe5b7225c432e1748`;
`mechanisms/geoschem_14.5.0/geoschem_fullchem_tuvx.yaml` md5 `188b03ff9036558336beea7569f6ce75`.
Pinned by `tests/test_fullchem_freeze_comments.py`.

Also vendored, not wired into any conversion row: `species_database.yml`
(consumed by `tools/audit_geoschem_n_ledger.py`), `fullchem_SulfurChemFuncs.F90`,
`fullchem_HetStateFuncs.F90`, `fullchem_AutoReduceFuncs.F90`,
`rateLawUtilFuncs.F90`, `commonIncludeVars.H`, `CHANGELOG_fullchem.md`
(Fortran reference sources for the heterogeneous families), and `atoms.kpp`
(KPP distribution, https://github.com/KineticPreProcessor/KPP — vendored for
completeness only; see the NOTES.md warning before ever wiring it in).

---

## GEOS-Chem fullchem — `origin_mechanisms/geoschem_14.8.0/`

Upstream repo: https://github.com/geoschem/geos-chem. All 10 fullchem files fetched
2026-11-01 via the GitHub contents API at ref **tag 14.8.0** (tag commit
`a4551f9442`, published 2026-09-15) — byte-identical to the tag by
construction; same manifest as `geoschem_14.5.0/` (9 files from
`KPP/fullchem/` + `run/shared/species_database.yml`), plus `atoms.kpp`
byte-copied from the 14.5.0 set (KPP distribution file). Conversion-impact
assessment (upstream deltas 14.5.0 → 14.8.0, the 8 new het functions):
`geoschem_14.8.0/NOTES.md`.

| mechanism | origin files (relative to repo root) | upstream source | copied | md5 status | conversion command | output YAML |
|---|---|---|---|---|---|---|
| fullchem | `origin_mechanisms/geoschem_14.8.0/fullchem/fullchem.eqn` (+ rate laws `fullchem_RateLawFuncs.F90`, `fullchem_SulfurChemFuncs.F90`, `fullchem_HetStateFuncs.F90`; upstream root `fullchem.kpp` also vendored) | geoschem/geos-chem `KPP/fullchem/`, tag 14.8.0 (`a4551f9442`) | 2026-11-01 | tag-exact by construction (contents-API fetch at ref) | `bash scripts/convert_geoschem.sh geoschem_14.8.0` (step 2: `scripts/geoschem_het_freeze.py`, self-gated) | `mechanisms/geoschem_14.8.0/geoschem_fullchem_het_1480.yaml` (1089 rows: gas 966 + het 123; webapp-hidden) |
| fullchem_gas | `origin_mechanisms/geoschem_14.8.0/fullchem/fullchem_gas.kpp` + `fullchem_gas.eqn` (both **DERIVED in-repo** from `fullchem.eqn` by `scripts/extract_gas_phase.py --family geoschem_14.8.0`; no upstream counterpart) | derived from geoschem/geos-chem `KPP/fullchem/fullchem.eqn` | 2026-11-01 | derived; extract is byte-gated against the committed copy by the script itself | `bash scripts/convert_geoschem.sh geoschem_14.8.0` (step 1 gates the extract, step 3 backup-gates `scripts/geoschem_tuvx_photolysis.py`) | `mechanisms/geoschem_14.8.0/geoschem_fullchem_tuvx_1480.yaml` (966 rows) |
| carbon | `origin_mechanisms/geoschem_14.8.0/carbon/carbon.eqn` (+ `carbon_Funcs.F90` rate laws; upstream root `carbon.kpp` also vendored) | geoschem/geos-chem `KPP/carbon/`, tag 14.8.0 (contents-API md5 MATCH ×3) | 2026-11-02 | per-file md5 table in `geoschem_14.8.0/NOTES.md` | `bash scripts/convert_carbon.sh` (byte-gated; `--keep-comments` — banner groups + `//` provenance into note fields, file header into description) | `mechanisms/geoschem_14.8.0/geoschem_carbon.yaml` (8 rows: 2 Arrhenius with the TROP toggle folded to 1 + 6 `geoschem-host-rate` slots k_Trop(1..3)/k_Strat(1..3); webapp-hidden until the Julia handler lands) |
| Hg | `origin_mechanisms/geoschem_14.8.0/Hg/Hg.eqn` (+ rate laws `Hg_RateLawFuncs.F90`, het state `Hg_HetStateFuncs.F90`; upstream root `Hg.kpp` also vendored) | geoschem/geos-chem `KPP/Hg/`, tag 14.8.0 (contents-API md5 MATCH ×4) | 2026-11-02 | per-file md5 table in `geoschem_14.8.0/NOTES.md` | `bash scripts/convert_hg.sh` (byte-gated; `--keep-comments`) | `mechanisms/geoschem_14.8.0/geoschem_hg.yaml` (94 rows: 36 gas [5 three-body NUMDEN folds + 16 Arrhenius + 15 gc-troe-branch] + 35 `gc-het-hg` cloud rows + 23 photolysis host-J placeholders; webapp-hidden until the Julia handlers land) |

Output pins (re-frozen 2026-11-02 with the `--keep-comments` layers — same
additive-only change as the 14.5.0 twins, see that family's pins):
`mechanisms/geoschem_14.8.0/geoschem_fullchem_het_1480.yaml` md5 `0cc4c8a2616091f30d3d551e96bb22a1`;
`mechanisms/geoschem_14.8.0/geoschem_fullchem_tuvx_1480.yaml` md5 `5226a3f3c8381f8fb39fc8076e7d886f`.
Het census vs the 14.5.0 freeze (1080): +9 = 8 het (5 `SO2uptkby*` uptake +
`HMSDecomp`/`HMSOxidation` so2-mp + `K_MDL` cloud-mdl) + 1 gas
(`MDL + OH = HCOOH + HO2`); species 357 → 363; state-second-order 15 → 19.
Julia runtime: `julia_runner/src/GEOS_Chem/het/so2mp.jl` (`GEOS_Chem_So2MP`/`GEOS_Chem_CloudMDL`)
+ the `kii-limiting` uptake extension — tests
`julia_runner/test/test_geos_het_rates.jl` (P4 block) and fixture
`julia_runner/fixtures/het_so2mp_fixture.yaml`.

---

## WRF-Chem — `origin_mechanisms/wrf_chem_v4.8.0/`

Upstream: https://github.com/wrf-model/WRF, tag **v4.8.0**, commit
`06d4240ae989cc3e50af412bb472df3d9048783c`, path `chem/KPP/mechanisms/<m>/`.
All 30 mechanism dirs (190 files, ~1.7 MB) are **byte-identical** to the tag
(`diff -rq` empty per dir; per-mechanism verdict table in
`wrf_chem_v4.8.0/NOTES.md`; NCAR/UCAR license in `wrf_chem_v4.8.0/LICENSE.txt`).

| mechanism | origin files | upstream source | copied | md5 status | conversion command | output YAML |
|---|---|---|---|---|---|---|
| all 30 below | `origin_mechanisms/wrf_chem_v4.8.0/<m>/<m>.def` (entry; `.eqn`/`.spc`/`atoms_red`/`.equiv` resolved relative to it) | wrf-model/WRF tag v4.8.0 (06d4240a), `chem/KPP/mechanisms/<m>/` | 2026-11-01 | every dir clone-identical (layer-a `diff -rq` vs the tag; only cbm4 ships a `.def.org`, an upstream-own strip) | `bash scripts/convert_wrf_chem.sh` (discovers all 30 dirs; per mechanism: `python3 kpp_cantera_converter.py origin_mechanisms/wrf_chem_v4.8.0/<m>/<m>.def -o mechanisms/wrf_chem_v4.8.0/<m>.yaml --no-species-thermo --engine chemmechsim`; byte-gated per output, drift → exit 1) | `mechanisms/wrf_chem_v4.8.0/<m>.yaml` |

The 30 mechanisms (origin dir → output YAML, all under `mechanisms/wrf_chem_v4.8.0/`):

| # | mechanism | output YAML |
|---|---|---|
| 1 | cb05_sorg_aq | `mechanisms/wrf_chem_v4.8.0/cb05_sorg_aq.yaml` |
| 2 | cb05_sorg_vbs_aq | `mechanisms/wrf_chem_v4.8.0/cb05_sorg_vbs_aq.yaml` |
| 3 | cbm4 | `mechanisms/wrf_chem_v4.8.0/cbm4.yaml` |
| 4 | cbmz_bb | `mechanisms/wrf_chem_v4.8.0/cbmz_bb.yaml` |
| 5 | cbmz_mosaic | `mechanisms/wrf_chem_v4.8.0/cbmz_mosaic.yaml` |
| 6 | crimech | `mechanisms/wrf_chem_v4.8.0/crimech.yaml` |
| 7 | cri_mosaic_4bin_aq | `mechanisms/wrf_chem_v4.8.0/cri_mosaic_4bin_aq.yaml` |
| 8 | cri_mosaic_8bin_aq | `mechanisms/wrf_chem_v4.8.0/cri_mosaic_8bin_aq.yaml` |
| 9 | gocartracm | `mechanisms/wrf_chem_v4.8.0/gocartracm.yaml` |
| 10 | mozart | `mechanisms/wrf_chem_v4.8.0/mozart.yaml` |
| 11 | mozart_mosaic_4bin | `mechanisms/wrf_chem_v4.8.0/mozart_mosaic_4bin.yaml` |
| 12 | mozart_mosaic_4bin_aq | `mechanisms/wrf_chem_v4.8.0/mozart_mosaic_4bin_aq.yaml` |
| 13 | mozcart | `mechanisms/wrf_chem_v4.8.0/mozcart.yaml` |
| 14 | nmhc9 | `mechanisms/wrf_chem_v4.8.0/nmhc9.yaml` |
| 15 | racm | `mechanisms/wrf_chem_v4.8.0/racm.yaml` |
| 16 | racm_esrlsorg | `mechanisms/wrf_chem_v4.8.0/racm_esrlsorg.yaml` |
| 17 | racm_esrlsorg_aqchem | `mechanisms/wrf_chem_v4.8.0/racm_esrlsorg_aqchem.yaml` |
| 18 | racm_mim | `mechanisms/wrf_chem_v4.8.0/racm_mim.yaml` |
| 19 | racmpm | `mechanisms/wrf_chem_v4.8.0/racmpm.yaml` |
| 20 | racm_soa_vbs | `mechanisms/wrf_chem_v4.8.0/racm_soa_vbs.yaml` |
| 21 | racm_soa_vbs_aqchem | `mechanisms/wrf_chem_v4.8.0/racm_soa_vbs_aqchem.yaml` |
| 22 | racm_soa_vbs_het | `mechanisms/wrf_chem_v4.8.0/racm_soa_vbs_het.yaml` |
| 23 | racmsorg | `mechanisms/wrf_chem_v4.8.0/racmsorg.yaml` |
| 24 | racmsorg_aqchem | `mechanisms/wrf_chem_v4.8.0/racmsorg_aqchem.yaml` |
| 25 | radm2 | `mechanisms/wrf_chem_v4.8.0/radm2.yaml` |
| 26 | radm2sorg | `mechanisms/wrf_chem_v4.8.0/radm2sorg.yaml` |
| 27 | saprc99 | `mechanisms/wrf_chem_v4.8.0/saprc99.yaml` |
| 28 | saprc99_mosaic_4bin_vbs2 | `mechanisms/wrf_chem_v4.8.0/saprc99_mosaic_4bin_vbs2.yaml` |
| 29 | saprc99_mosaic_8bin_vbs2_aq | `mechanisms/wrf_chem_v4.8.0/saprc99_mosaic_8bin_vbs2_aq.yaml` |
| 30 | t1_mozcart | `mechanisms/wrf_chem_v4.8.0/t1_mozcart.yaml` |

---

## MCM — `origin_mechanisms/mcm_v3.3.1/`

Upstream: the Master Chemical Mechanism **website export** from
http://mcm.york.ac.uk/ (MCM v3.3.1 — there is no git repository; citations in
`mcm_v3.3.1/NOTES.md`). The copies were md5-verified against this repo's
former `cantera_runner/examples/mcm/` originals at copy time (the MCM has no upstream bytes
to diff against).

| mechanism | origin files | upstream source | copied | md5 status | conversion command | output YAML |
|---|---|---|---|---|---|---|
| mcm_isoprene | `origin_mechanisms/mcm_v3.3.1/mcm_isoprene.kpp` (includes `mcm_isoprene.eqn`; rate constants via `-f constants_mcm.f90`) | mcm.york.ac.uk v3.3.1 export (isoprene scheme: Jenkin et al., ACP 15, 11433, 2015) | 2026-11-01 | md5-verified vs former `cantera_runner/examples/mcm/` copies (per-file table in `mcm_v3.3.1/NOTES.md`) | `bash scripts/convert_mcm.sh` — 2-step chain: (1) converter → intermediate, (2) `scripts/mcm_tuvx_photolysis.py` → final. **PINNED BYTES**: step 1 currently aborts with DIFF — the WRF registry `j` entry hijacks MCM `J(...)` calls at HEAD (full verdict + repro details in `mcm_v3.3.1/NOTES.md`); the script never installs regenerated bytes over a pinned output | chain: `mechanisms/mcm_v3.3.1/mcm_isoprene_converted_v2.yaml` (intermediate; webapp-hidden) → `mechanisms/mcm_v3.3.1/mcm_isoprene_tuvx.yaml` (md5 `5acdca3a7fe9e309bfe83f2bae750e3a`) |
| mcm_full | `origin_mechanisms/mcm_v3.3.1/mcm_full.kpp` (+ `mcm_full.eqn`) | mcm.york.ac.uk v3.3.1 export | 2026-11-01 | md5-verified vs former `cantera_runner/examples/mcm/` copies | — source vendored, no standard output | — |
| mcm_alkanes_alkenes | `origin_mechanisms/mcm_v3.3.1/mcm_alkanes_alkenes.kpp` (+ `.eqn`) | mcm.york.ac.uk v3.3.1 export | 2026-11-01 | md5-verified vs former `cantera_runner/examples/mcm/` copies | — source vendored, no standard output | — |
| mcm_export_0530 | `origin_mechanisms/mcm_v3.3.1/mcm_export_0530.kpp` (+ `.eqn`) | mcm.york.ac.uk v3.3.1 export | 2026-11-01 | md5-verified vs former `cantera_runner/examples/mcm/` copies | — source vendored, no standard output | — |

Historical converted variants (chamber runs, sensitivity series) remain under
`cantera_runner/examples/mcm/` as data snapshots; `cantera_runner/examples/mcm/mcm_isoprene_converted_v2.yaml`
is the pinned historical reference `scripts/convert_mcm.sh` gates against, and
`convert_mcm.sh` installs its bytes at
`mechanisms/mcm_v3.3.1/mcm_isoprene_converted_v2.yaml`
when that intermediate is absent (bootstrap/pinned-install path).

---

## Output census and gating

- `mechanisms/` holds **38 YAMLs = 32 webapp-visible + 6 hidden**, one per
  family subdir (`geoschem_14.5.0/` 2, `geoschem_14.8.0/` 4,
  `wrf_chem_v4.8.0/` 30, `mcm_v3.3.1/` 2;
  `webapp/app.py::WEBAPP_HIDDEN_MECHS` = `geoschem_fullchem_het`,
  `geoschem_fullchem_het_1480`, `geoschem_fullchem_tuvx_1480`,
  `mcm_isoprene_converted_v2`, `geoschem_carbon`, `geoschem_hg` — the webapp
  worker cannot lower the het freezes, the 1480 pair is pending
  crosswalk/X_INIT coverage for its 6 new species, carbon's 6
  `geoschem-host-rate` slot rows and Hg's 35 `gc-het-hg` rows + 23 host-J
  photolysis placeholders have no Julia runtime handler yet; no stray
  top-level YAMLs;
  the census is pinned by `tests/test_scenario.py`.
- Gate semantics per family script:
  - `convert_wrf_chem.sh` — pure byte gate (`cmp`) per mechanism; drift exits 1.
  - `convert_geoschem.sh` — step 1 extract byte-gate; step 2 het freeze
    self-gate (`byte-reproducible: OK`); step 3 backup + `cmp` over the tuvx
    YAML and the 4 photolysis CSVs.
  - `convert_mcm.sh` — byte-first, then parsed-YAML content equality
    (converter bytes are PYTHONHASHSEED-dependent); pinned bytes are never
    overwritten; at current HEAD it fails closed at the step-1 gate by design.
