# Brune et al. (2024) F0AM input archive — download target

This directory is intentionally empty in the repository. It holds third-party
material that is **not distributed** with AtmoCantera:

> Brune, W. H., Nguyen, T. B., Wennberg, P. O., Crounse, J. D., and Miller, D. O.:
> *Comparison of Isoprene Chemical Mechanisms with Chamber and Field Observations*,
> ACS Earth and Space Chemistry, 8, 2256–2269, https://doi.org/10.1021/acsearthspacechem.4c00196, 2024.
>
> Model input and code, Penn State Data Commons, https://doi.org/10.26208/1HV3-4S20
> (download page: https://www.datacommons.psu.edu/commonswizard/MetadataDisplay.aspx?Dataset=6416)

## When it is needed

Only to rebuild `../d789025_wide.csv`, the input table of the chamber
simulation, when that table is missing or changed. The table itself is part
of the repository (see `../README.md`).

## How to obtain it

```bash
bash ../fetch_input.sh                                  # here
bash AtmoCantera_v1.0_GMD/reproduce.sh input                      # or from the repository root
```

This downloads the ZIP, checks its SHA-256, unpacks it here and derives
`../d789025_wide.csv`. The same steps by hand:

1. Open the download page above and download the ZIP archive
   `brune-et-al-focused-isoprene-experiment-at-the-california-institute-of-technology-fixcit-photochemical-box-modeling-2024.zip`.
2. Unpack it into this directory, so that this file sits next to

   ```
   brune-et-al-focused-isoprene-experiment-at-the-california-institute-of-technology-fixcit-photochemical-box-modeling-2024/
   ├── f0am/                            F0AM driver scripts (MATLAB)
   ├── input-file-matlab/
   │   └── FIX_merge_clean_20200629_20240525_rev.mat   <- read by src/mat_loader.py
   ├── mcm-based-chemical-mechanisms/   MCM v3.3.1 variants (MATLAB)
   ├── ricm-chemical-mechanism/         reduced isoprene mechanism (MATLAB)
   ├── update-2024-08-29/               plotting scripts
   └── PennState_DataCommons_Brune_FIXCIT_v2.pdf      data documentation
   ```

3. Regenerate the table (see `../README.md`):

   ```bash
   cd ../../src
   python data_extractor.py        # writes ../data/d789025_wide.csv
   ```

## What AtmoCantera takes from it

| File in the archive | Used for |
|---|---|
| `input-file-matlab/FIX_merge_clean_20200629_20240525_rev.mat` | observations, chamber conditions and photolysis frequencies of all 15 experiments (`fxc` struct) |
| `mcm-based-chemical-mechanisms/MCM_wall_loss_IEPOX.m`, `MCM_wall_loss_slow_IEPOX.m` | IEPOX wall-loss rates: `1/(2 h)` after water is added, `1/(48 h)` before |
| `f0am/FIX_F0AM_20240529_ivard24hl0wvar_Jtest2.m` | dilution factor `kdil = 1/(24 h)`; switching between the two IEPOX wall-loss files |

The MATLAB code itself is not executed; AtmoCantera re-implements the relevant
settings in `cantera_sim/environment.py` (`ChamberEnvironment`).

## Terms

The archive is published by its authors on Penn State Data Commons. Its terms
are theirs to set; do not commit the ZIP or its contents to this repository,
and cite the DOI above when you use the data.
