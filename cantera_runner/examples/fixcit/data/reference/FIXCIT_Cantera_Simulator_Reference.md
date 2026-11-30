# FIXCIT d789025 Cantera Simulator Reference

Data source: Brune et al. 2024, FIXCIT campaign at Caltech chamber.
.mat file: `FIX_merge_clean_20200629_20240525_rev.mat` (105 fields, 11652 time points).

Companion CSV files in this directory:
- `j_values_reference.csv` — full J-value mapping (36 entries)
- `species_reference.csv` — all 98 fields with units and MCM species mapping
- `experiment_metadata.csv` — 15 experiment bounds + CH3ONO additions

---

## 1. Data Overview

| Property | Value |
|----------|-------|
| Total time points | 11652 |
| DOY range | 7.816 – 30.047 |
| Time resolution | ~30 seconds |
| Number of experiments | 15 |
| Chamber pressure | ~1000 hPa (constant) |
| Temperature range | 25–42 degC |

---

## 2. What Constrains the Simulation

The F0AM simulation uses these categories of constraints from the .mat file:

### 2a. J-values (photolysis rates) — all interpolated from .mat

ALL 35 J-values + JCH3ONO are passed to the solver from the .mat file.
They are NOT calculated from MCM parameterization (MCMv331_J.m) in FIXCIT runs.

| Has real data | J values | Category |
|---------------|----------|----------|
| YES (23) | J1, J2, J3, J4, J7, J11, J12, J14, J15, J16, J17, J18, J19, J20, J22, J23, J24, J31, J32, J33, J34, J35, JCH3ONO | actively constrain simulation |
| NO (12) | J5*, J6*, J8, J13, J21, J41, J51-J56 | zero in .mat, no photolysis |

*J5/J6 have anomalous raw values (up to 1e16), filtered to zero by the mat_loader anomaly filter.

### 2b. Inorganic species — used as constraints in F0AM

F0AM constrains these inorganic species directly (lines 110-122 of F0AM driver):

| Species | .mat field | Unit in .mat | F0AM conversion | Notes |
|---------|-----------|-------------|----------------|-------|
| O3 | o3 | ppbv | none | |
| NO | no | ppbv | none | |
| NO2 | no2 | ppbv | none | |
| CO | co | ppbv | none | |
| H2O2 | h2o2 | pptv | /1000 → ppbv | |
| HNO3 | hno3 | ppbv | none | |
| HO2NO2 | pna | ppbv | none | |
| OH | OH_chem | pptv | /1000 → ppbv, median-smoothed, negatives→1e-5 | |
| HO2 | HO2 | pptv | /1000 → ppbv, negatives→1e-5 | |

### 2c. Organic species — used as constraints in F0AM (MCM mapping)

F0AM maps observed species to MCM mechanism species with specific splitting ratios:

| Observation | .mat field | Unit | MCM species | Split ratio |
|-------------|-----------|------|-------------|-------------|
| Isoprene | isop | ppbv | C5H8 | 1:1 |
| MVK | mvk | ppbv | MVK | 1:1 |
| MACR | mac | ppbv | MACR | 1:1 |
| CH3OOH | ch3ooh | ppbv | CH3OOH | 1:1 |
| Acetic acid | acetic | ppbv | CH3CO2H + METACETHO | shared |
| CHEX | chx | count | CHEX | 1:1 |
| HCOOH | hcooh | ppbv | HCOOH | 1:1 |
| MBO peroxy | mboo2 | ppbv | MBOAO2 + MBOBO2 | 50%/50% |
| IEPOX | iepox | ppbv | IEPOXA + IEPOXB + IEPOXC | 1/3 each |
| ISOPOOH | isopooh | ppbv | ISOPAOOH + ISOPBOOH + ISOPCOOH + ISOPDOOH | 35%/25%/30%/10% |
| HAC | hac | ppbv | ACETOL | 1:1 |
| HCHO | hcho | ppbv | HCHO | 1:1 |
| MGLYOX | mglyox | ppbv | MGLYOX | 1:1 |
| PINAL | pinal | ppbv | PINAL | all zero |
| CH3ONO | ch3ono | ppbv | CH3ONO | 1:1 (chamber OH source) |
| M22C4 | m22c4 | ppbv | M22C4 | ~constant 1e-5 |

### 2d. Environmental constraints

F0AM uses these environmental fields:

| Variable | .mat field(s) | F0AM usage |
|----------|--------------|------------|
| Temperature | max(neart, fart) | median-smoothed, converted to K (+273.14) |
| Relative humidity | rh | nearest interpolation |
| Water vapor | max(wv_near, wv_far) | nearest interpolation |
| Pressure | p (constant 1000 hPa) | met.P = 1000 hPa |
| SZA | NOT from .mat | set to zeros (chamber, not outdoor) |

### 2e. CH3ONO additions (episodic OH source)

CH3ONO is added during specific experiments to generate OH via photolysis (JCH3ONO).
See `experiment_metadata.csv` for start/end times and mixing ratios.

---

## 3. Data NOT used as constraints (but present in .mat)

These fields are in the .mat file but NOT used as F0AM constraints:

- **Instrument flags**: UVflag, lamps, FIXBagFlag, flag_o3_ohsi, flag_propane, C3F6FlowMeter_On, NOFlowMeter_On
- **Instrument readings**: OHUVAvg, OH_int, OH_wave, HO2i, O3H2Oint_near, O3H2Oint_far
- **Derived quantities**: M_near, M_far, es, es_near, es_far, CellTempAvg, CellPressAvgCorr
- **Additional species**: glyc, hoch2cho, isop_cd, isopn, mhp, m22c4 (only CH3OOH and MBO equivalents used)
- **High-res arrays**: doyi, filter_expi (88000 points, different time resolution)

---

## 4. Cantera Simulator Design Notes

### 4a. J-value handling

In the Cantera simulator, J-values must be provided as time-varying constraints
(like the F0AM approach). The Cantera custom rates infrastructure already supports
this via `ChamberEnvironment.set_j_values()`.

Key design decisions:
- Use measured J-values from the CSV as time-series constraints
- 23 J-values have real data; 12 are zero (those photolysis channels are inactive)
- JCH3ONO is the chamber-specific OH source (distinct from atmospheric J-values)

### 4b. Species initialization and constraints

F0AM uses a "constrained species" approach for 9 inorganics and ~16 organics.
For Cantera, decide between:
- **Full constraint**: force species to match observations at every timestep
- **Initial conditions only**: set from observations at experiment start, then let chemistry evolve

The current `fixcit_simulate.py` uses initial conditions only. F0AM uses full constraint.

### 4c. Species splitting

IEPOX and ISOPOOH observations represent sums of multiple MCM isomers.
F0AM uses fixed splitting ratios:
- IEPOX → IEPOXA (1/3), IEPOXB (1/3), IEPOXC (1/3)
- ISOPOOH → ISOPAOOH (35%), ISOPBOOH (25%), ISOPCOOH (30%), ISOPDOOH (10%)

These ratios are hardcoded assumptions, not measured.

### 4d. Unit conversions

.mat file uses CGS/atmospheric units; Cantera uses SI:
- ppbv → mole fraction: multiply by 1e-9
- pptv → mole fraction: multiply by 1e-12
- degC → K: add 273.15
- J-values: already in s^-1 (same in both systems)
- Concentrations: Cantera uses kmol/m^3 internally

### 4e. Time axis

DOY (fractional day of year) is the common time coordinate.
Conversion: DOY → seconds = (doy - doy_start) * 86400
F0AM uses dt = 2/(24*60) DOY = 2-minute time step.

---

## 5. Source Files

| File | Purpose |
|------|---------|
| `f0am/FIX_F0AM_20240529_*.m` | F0AM driver: defines constraints, runs simulation |
| `mcm-based-chemical-mechanisms/MCMv331_J.m` | MCM J-value parameterization (NOT used in FIXCIT) |
| `mcm-based-chemical-mechanisms/MCMv331_AllRxns.m` | Full MCM v3.3.1 reaction definitions |
| `mcm-based-chemical-mechanisms/CH3ONOPhoto.m` | CH3ONO photolysis rate definition |
| `mcm-based-chemical-mechanisms/MCMv331_Inorg_Isoprene.fac` | KPP-format mechanism file |
| `input-file-matlab/FIX_merge_clean_*.mat` | Observational data (this file) |
