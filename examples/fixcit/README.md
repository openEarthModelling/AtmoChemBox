# FIXCIT d789025 Chamber Experiment

Reproduces Figure 4 from Brune et al. 2024 using FIXCIT d789025 observational data.

## Directory Structure

```
examples/fixcit/
├── data/                        # Raw observational data (copied from cantera-simulator)
│   └── d789025/
│       ├── Characterizations/   # Chamber characterization files (light flux, particle loss)
│       ├── Datasets/            # Instrument observational datasets
│       ├── Publications/        # Related publications metadata
│       ├── Experiment_*.txt     # Experiment description
│       └── manifest.txt
├── src/                         # Python source scripts
│   ├── icarus_loader.py         # Parses ICARUS YAML+CSV data files
│   ├── data_extractor.py        # Extracts species time series for Figure 4 panels
│   ├── j_values.py              # Computes J_H2O2 from actinic flux spectrum
│   ├── figure4.py               # Generates the 12-panel observation-only figure
│   ├── compare_with_paper.py    # Prints validation statistics
│   ├── compare_obs_sim.py       # Compares observations with simulation results
│   ├── fixcit_simulate.py       # Chamber simulation entry point
│   ├── plot_simulation.py       # Plots simulation vs observations
│   └── test_loader.py           # Quick validation for icarus_loader
├── output/                      # Processed output
│   ├── d789025_raw.csv          # Extracted raw species data
│   └── d789025_smoothed.csv     # 60-second binned smoothed data
└── results/                     # Generated figures and simulation outputs
    ├── figure4_d789025.png/.pdf
    ├── sim_vs_obs.png/.pdf
    └── sim_output/              # Chamber simulation CSV outputs
```

## Quick Start

```bash
cd examples/fixcit/src
python figure4.py              # Generate 12-panel observation figure
python compare_with_paper.py   # Print validation statistics
python fixcit_simulate.py      # Run chamber simulation
python plot_simulation.py      # Plot simulation vs observations
```

## Data Sources

| Instrument | Dataset ID | Species |
|------------|-----------|---------|
| RHTO3NOx | 1216 | T, RH, O3, NO, NO2 |
| PTR-TOF-MS | 1220 | Isoprene |
| FORM-LIF | 1217 | HCHO |
| CF3O-TripleQ-CIMS | 1219 | IEPOX, ISOPOOH |
| GC-FID | 1218 | MACR, MVK |
| CF3O-TOF-CIMS | 1221 | HAC |
| GTHOS_OH | 1213 | OH |
| GTHOS_HO2 | 1214 | HO2 |
