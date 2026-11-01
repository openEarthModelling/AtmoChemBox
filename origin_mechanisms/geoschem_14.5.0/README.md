# GEOS-Chem fullchem mechanism — vendored upstream sources

Upstream: https://github.com/geoschem/geos-chem (KPP mechanism under `KPP/fullchem/`,
species database under `run/shared/species_database.yml`).

## Provenance

This directory is a **14.5.0-dev snapshot**, NOT the exact 14.5.0 release tag.

- 9 of the 10 upstream-copied files are byte-identical to upstream `main` at
  commit **fa0c2354f1** (2025-04-09, "Added hotfixes for PR #2800 (Fixes for
  carbon sim)", post-14.5.2 / dev-14.6.0 era):
  fullchem.eqn, fullchem.kpp, fullchem_RateLawFuncs.F90,
  fullchem_SulfurChemFuncs.F90, fullchem_AutoReduceFuncs.F90,
  fullchem_HetStateFuncs.F90, rateLawUtilFuncs.F90, commonIncludeVars.H,
  CHANGELOG_fullchem.md.
- `species_database.yml` is byte-identical to release tag **14.5.0**
  (2024-11-08; identical in that tag's `run/shared/` and `run/GEOS/`).
- Closest release tag: 14.5.0 — 6/10 files identical; 4 files differ there
  (fullchem.kpp, fullchem_AutoReduceFuncs.F90, commonIncludeVars.H,
  fullchem_HetStateFuncs.F90) because they carry post-14.5.0 main-branch
  changes (debugBox THREADPRIVATE refactor, `#ifdef KPP_INTEGRATOR_AUTOREDUCE`
  guard, `#INLINE F90_RCONST_USE` rename + `#MINVERSION 3.2.0`).
- The directory name `geoschem_14.5.0` (no `-dev` suffix) is pinned by the
  tests and scripts that consume it; see per-file md5 table below.

Verified 2026-11-01 against upstream via the GitHub contents API.

## Per-file md5 verdicts

Vendored file       vs tag 14.5.0   vs main fa0c2354f1
------------------  --------------  --------------------
fullchem.eqn        MATCH           MATCH
fullchem.kpp        DIFF            MATCH
fullchem_RateLawFuncs.F90   MATCH   MATCH
fullchem_SulfurChemFuncs.F90 MATCH  MATCH
fullchem_AutoReduceFuncs.F90 DIFF   MATCH
fullchem_HetStateFuncs.F90  DIFF    MATCH
rateLawUtilFuncs.F90        MATCH   MATCH
commonIncludeVars.H         DIFF    MATCH
CHANGELOG_fullchem.md       MATCH   MATCH
species_database.yml        MATCH   DIFF (= tag 14.5.0 version)

Vendored md5s (2026-11-01):

```
658f618b5b2895d47c857457c58cbc99  CHANGELOG_fullchem.md
82452c24df24d63a40229ca7753b7ae7  commonIncludeVars.H
c6c7e60914326f46ad90ba45eceebb87  fullchem_AutoReduceFuncs.F90
d29833439c575ce8239d0570896705a4  fullchem.eqn
1ca40a191186141f16e16ee598069356  fullchem_gas.eqn   (DERIVED)
50d8ad544bc90594df6bdb66db653894  fullchem_gas.kpp   (DERIVED)
7e5e270a20170ab9756a4132ac4e02bc  fullchem_HetStateFuncs.F90
2fa3152f886c8af58c0cec8a7cf74ee4  fullchem.kpp
13877cdcff42bf6131a480f1c9f3a7e1  fullchem_RateLawFuncs.F90
2b59861717d30a391d12d5a68ab652eb  fullchem_SulfurChemFuncs.F90
6415b6bad95f101ec8cfac8bec0a5e5d  rateLawUtilFuncs.F90
1ccb418917a588764cdcb89425b3d357  species_database.yml
a29cd43dfe4cbdab54fcb157233dd391  atoms.kpp          (see NOTES.md)
```

## Derived files

- `fullchem_gas.eqn` — DERIVED. Generated from `fullchem.eqn` by
  `scripts/extract_gas_phase.py` (gas-phase-only filter: drops the
  heterogeneous/cloud rows). Committed so the frozen converter outputs stay
  reproducible without re-running the extractor.
- `fullchem_gas.kpp` — DERIVED. Two-line `#INCLUDE` wrapper written by the
  same script (`#INCLUDE atoms.kpp` + `#INCLUDE fullchem_gas.eqn`).

Upstream paths of the copied files: `KPP/fullchem/<name>` for all mechanism
files (incl. commonIncludeVars.H, rateLawUtilFuncs.F90, CHANGELOG_fullchem.md);
`run/shared/species_database.yml` for the species database. `fullchem_gas.*`
have no upstream counterpart (derived in-repo); `atoms.kpp` comes from the KPP
distribution (see NOTES.md).
