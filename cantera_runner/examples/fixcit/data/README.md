# Inputs of the FIXCIT chamber simulation

| Path | Content |
|---|---|
| `d789025_wide.csv` | Observations and chamber conditions for the FIXCIT campaign (11 652 rows, 58 columns) |
| `experiment_metadata.csv` | Start and end day of year for all 15 experiments. Experiment 14 is the 28 January case used in the paper. |

## Origin of `d789025_wide.csv`

The table is a direct export of `fxc`, the struct in
`FIX_merge_clean_20200629_20240525_rev.mat` of the model-input archive of
Brune et al. (2024) (Penn State Data Commons,
https://doi.org/10.26208/1HV3-4S20): one column per field, named
`<field>_<unit>`. Negative values are clamped to zero and photolysis
frequencies above 1 s⁻¹ (instrument artefacts in unused channels) are
zeroed during export, including anomalies in the NO₃ photolysis channels
(MATLAB fields `J5` and `J6`). The chamber environment interpolates the
exported observations at run time.

The upstream record and download reviewed did not specify redistribution
terms. See [Third-party material](../../../../THIRD_PARTY.md#fixcit-chamber-observations)
for attribution. Cite the dataset DOI and Brune et al. (2024, ACS
Earth Space Chem., 8, 2256–2269) when using the data. The table's SHA-256 is
`7e56b6d9ee52194f65777be860b12a8aaf130e4cc0f2d8fce80845dcb2d69f45`.

The [field map](../observations.py) records the MATLAB field, column name and
unit used for each exported series. The [FIXCIT setup](../case.py) gives the
corresponding MCM species and the constraints used by AtmoCantera.

The archive's `f0am/FIX_F0AM_20240529_ivard24hl0wvar_Jtest2.m` gives the
F0AM dilution setting of `1/(24 h)`. In `mcm-based-chemical-mechanisms/`, the scripts
`MCM_wall_loss_slow_IEPOX.m` and `MCM_wall_loss_IEPOX.m` give the dry and
wet wall-loss rates, respectively. The paper's FIXCIT run uses the dilution
setting documented in the [benchmark README](../README.md).

## Rebuilding the table

From the repository root:

```bash
bash AtmoCantera_v1.0_GMD/reproduce.sh input
```

With the bundled CSV intact, this command verifies its SHA-256 offline.
If the table needs rebuilding, it downloads and verifies the ZIP in
`${XDG_CACHE_HOME:-~/.cache}/atmocantera/fixcit/`, extracts only the MAT
member to a temporary directory, and replaces the table after verifying
the new CSV's checksum.

To use an existing ZIP from the [Penn State Data Commons download page](https://www.datacommons.psu.edu/commonswizard/MetadataDisplay.aspx?Dataset=6416):

```bash
python -m cantera_runner.examples.fixcit.prepare_input --archive /path/to/archive.zip
```

## Things to know about the 28 January experiment (index 14)

The time axis below is hours after the start of the experiment window
(day of year 28.7493–29.1061 in the file), not the clock times in the prose
of Brune et al. (2024):

| Time (h) | What the file shows |
|---|---|
| 0.00 | isoprene 112 ppbv, NO2 23 ppbv, O3 5 ppbv, H2O 0.09 %, 25.8 °C |
| 0.60 | CH3ONO steps to 200 ppbv (stays there until 7.72 h) |
| 1.11 | lights on: J(NO2) = 8.1×10⁻⁴ s⁻¹ (18 % of full power), J(H2O2) = 1.0×10⁻⁶ s⁻¹ |
| 3.6–3.7 | water added: H2O rises from 0.12 % to 0.83 % |
| 4.11 | lights off |
| 4.2–6.0 | O3 added: 130 → 714 ppbv |
| 6.6 | NO added: 0.02 → 284 ppbv, titrating O3 to a few ppbv; NO2 rises to 529 ppbv |
| 8.56 | end of the window |
