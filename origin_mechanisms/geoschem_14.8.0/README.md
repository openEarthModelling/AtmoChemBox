# GEOS-Chem fullchem mechanism — vendored upstream sources (14.8.0)

Upstream: https://github.com/geoschem/geos-chem (KPP mechanism under `KPP/fullchem/`,
species database under `run/shared/species_database.yml`).

## Provenance

This directory is the exact **release tag 14.8.0** (published 2026-09-15,
tag commit `a4551f9442183bb572b23e9c2d362e2d34420d3a`). All 10 files were
fetched 2026-11-01 via the GitHub contents API at `ref=14.8.0` and are
byte-identical to the tag by construction (base64 `content` written verbatim).

**NOT wired into any conversion row** (2026-11-01 status): the frozen outputs
under `mechanisms/geoschem_14.5.0/` still convert from
`origin_mechanisms/geoschem_14.5.0/`. Vendoring 14.8.0 is the first step of the
14.8.0 upgrade assessment — conversion requires new registry entries (see
NOTES.md) before the pipeline can be pointed here.

## Per-file md5s (2026-11-01)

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
