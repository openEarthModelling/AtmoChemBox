# GEOS-Chem 14.8.0 mechanisms — vendored upstream sources

Upstream: https://github.com/geoschem/geos-chem (KPP mechanisms under
`KPP/<mechanism>/`, species database under `run/shared/species_database.yml`).

## Layout (2026-11-02 subfolder split)

The 14.8.0 family carries THREE mechanisms, one per-mechanism subfolder
mirroring upstream `KPP/<mechanism>/`; shared files stay at the family root:

```
geoschem_14.8.0/
  fullchem/   fullchem.eqn + rate laws (fullchem_{RateLaw,SulfurChem,HetState,
              AutoReduce}Funcs.F90) + fullchem.kpp + the DERIVED gas-only
              extract (fullchem_gas.{eqn,kpp} — scripts/extract_gas_phase.py)
  carbon/     carbon.eqn + carbon_Funcs.F90 + carbon.kpp
  Hg/         Hg.eqn + Hg_RateLawFuncs.F90 + Hg_HetStateFuncs.F90 + Hg.kpp
  (root)      atoms.kpp, commonIncludeVars.H, rateLawUtilFuncs.F90 (shared
              across all three mechanisms), species_database.yml
```

(The single-mechanism geoschem_14.5.0 family stays flat — no subfolders.)

## Provenance

This directory is the exact **release tag 14.8.0** (published 2026-09-15,
tag commit `a4551f9442183bb572b23e9c2d362e2d34420d3a`). All 10 fullchem files
were fetched 2026-11-01 via the GitHub contents API at `ref=14.8.0` and are
byte-identical to the tag by construction (base64 `content` written verbatim);
carbon (×3) and Hg (×4) files were vendored 2026-11-02 the same way
(per-file md5 verdicts in NOTES.md).

Wired conversion rows (see `origin_mechanisms/README.md`): fullchem →
`geoschem_fullchem_{het,tuvx}_1480.yaml`, carbon → `geoschem_carbon.yaml`,
Hg → `geoschem_hg.yaml` (all under `mechanisms/geoschem_14.8.0/`).

## Per-file md5s (2026-11-01; paths predate the subfolder split — fullchem
mechanism files now live under `fullchem/`)

```
40d252aa1d553613314561c50e944847  commonIncludeVars.H
5a64b8a10c658c7240ccefea34bcada3  CHANGELOG_fullchem.md
b03fc3061e8368c2aaf1bc411b74e110  fullchem_AutoReduceFuncs.F90
b41c46ec2ae3709cf82eba4c11565996  fullchem.eqn
705faf585c4ca7cae2a79e08c824a325  fullchem_HetStateFuncs.F90
5c267504908e64a5dbda73a423cee6c1  fullchem.kpp
75b65d30a72593c68ce2fe9659d9f3e3  fullchem_RateLawFuncs.F90
8421fcff9edd67eb6031efde358cc1a2  fullchem_SulfurChemFuncs.F90
6415b6bad95f101ec8cfac8bec0a5e5d  rateLawUtilFuncs.F90   (= 14.5.0 copy)
b34769343cc20e80459b560933ac9dca  species_database.yml
```

Upstream paths of the copied files: `KPP/fullchem/<name>` for all mechanism
files (incl. commonIncludeVars.H, rateLawUtilFuncs.F90, CHANGELOG_fullchem.md);
`run/shared/species_database.yml` for the species database.

## What changed vs geoschem_14.5.0/ (2026-11-01 diff assessment)

- `rateLawUtilFuncs.F90` byte-identical. No gas-phase rate function changed
  (RateLawFuncs only renames the private constant `CRITRH`→`RH_35_PERCENT`
  and adds `RH_50_PERCENT`); fullchem.kpp bumps `#MINVERSION 3.2.0`→`3.5.0`.
- fullchem.eqn: +9 reaction rows (946 gas / 121 het, was 945/113), 5 K_CLD
  rows + 4 halide rows gain diagnostic products (PSO4AQ/PHMSAQ/LHMSAQ/PH2SO4),
  C3H8+OH A-coefficient fix (1.97d-12→1.97d-11, 2026/04/06).
- **8 new rate functions, all heterogeneous** (Travis2025 aerosol multiphase
  SO2/HMS chemistry + Yang2025 cloud methanediol): `SO2uptkbyH2O2/O3/TMIO2/
  NO2/CH2O`, `HMSDecomp`, `HMSOxidation`, `K_MDL`. None are in the converter
  registry yet — see NOTES.md for the conversion-impact analysis.
