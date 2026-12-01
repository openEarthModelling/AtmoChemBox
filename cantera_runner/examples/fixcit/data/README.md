# Inputs of the FIXCIT chamber simulation

| Path | Content |
|---|---|
| `d789025_wide.csv` | Observations and chamber conditions of the 2014 FIXCIT campaign: the table read by `src/fixcit_simulate.py` and by the Figure 4 script (11 652 rows at 30 s, 58 columns); part of the repository |
| `reference/experiment_metadata.csv` | Start/end day of year of the 15 experiments (index 14 = 28 January) |
| `reference/j_values_reference.csv` | Photolysis frequencies: MATLAB field → MCM label → reaction |
| `reference/species_reference.csv` | Observed species: MATLAB field → unit → MCM species |
| `reference/FIXCIT_Cantera_Simulator_Reference.md` | Notes on the data files and the F0AM processing of Brune et al. |
| `fetch_input.sh` | Confirms the SHA-256 of `d789025_wide.csv`; rebuilds the table from the archive of Brune et al. (2024) when it is missing or changed |
| `brune2024/` | Download target of that archive; not part of the repository (see `brune2024/README.md`) |

## Origin of `d789025_wide.csv`

The table is a direct export of `fxc`, the struct in
`FIX_merge_clean_20200629_20240525_rev.mat` of the model-input archive of
Brune et al. (2024) (Penn State Data Commons,
https://doi.org/10.26208/1HV3-4S20): one column per field, named
`<field>_<unit>`. Negative values are clamped to zero and photolysis
frequencies above 1 s⁻¹ (instrument artefacts in unused channels) are
zeroed by `src/mat_loader.py`. Nothing else is smoothed or interpolated:
the chamber environment of AtmoCantera interpolates the table at run time.

The dataset carries no licence text. The table is included so that the
benchmark of the paper can be run; cite the DOI and the paper (Brune et al.,
2024, ACS Earth Space Chem., 8, 2256–2269) when you use the data. Its SHA-256
is
`7e56b6d9ee52194f65777be860b12a8aaf130e4cc0f2d8fce80845dcb2d69f45`.

## Rebuilding the table

```bash
bash cantera_runner/examples/fixcit/data/fetch_input.sh     # from the repository root
bash AtmoCantera_v1.0_GMD/reproduce.sh input                          # the same, with the interpreter reproduce.sh uses
```

With the table intact the script only confirms its SHA-256. Otherwise it
downloads the archive (5.9 MB), checks its SHA-256, unpacks it into
`brune2024/` and runs `src/data_extractor.py`, which needs numpy, pandas
and scipy. Without internet access, download the archive in a browser from
the page named in `brune2024/README.md`, put the ZIP into `brune2024/` and
run the script again.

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
