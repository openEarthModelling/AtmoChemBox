# FIXCIT d789025 Figure 4 Reproduction

This directory reproduces Figure 4 from Brune et al. 2024 using d789025 observational data.

## Quick Start

```bash
cd scripts/fixcit_plot
python figure4.py          # Generate the 12-panel time-series plot
python compare_with_paper.py  # Print validation statistics
```

## Files

| File | Purpose |
|------|---------|
| `__init__.py` | Package marker |
| `icarus_loader.py` | Parses ICARUS YAML+CSV data files |
| `data_extractor.py` | Extracts all species for Figure 4 panels |
| `j_values.py` | Computes J_H2O2 from actinic flux spectrum |
| `figure4.py` | Generates the 12-panel time-series figure |
| `compare_with_paper.py` | Prints validation statistics |
| `test_loader.py` | Quick validation test for the loader |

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

## Data Location

All observational data files are located in `../cantera-simulator/data/fixcit/d789025/`.
