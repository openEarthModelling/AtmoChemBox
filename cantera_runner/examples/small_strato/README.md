# Chapman + NOx verification (Sect. 3.2)

A ten-reaction stratospheric mechanism — the pure-oxygen Chapman cycle
(R1–R4) plus the NOx-catalysed O3 destruction cycle (R8–R10) and the O(1D)
chemistry (R5–R7) — is converted to Cantera YAML and run under constant and
diurnal photolysis. The results are compared with two analytical relations:
the Chapman steady state and the Leighton relationship. This is the first
benchmark of the paper (Table 2, Fig. 3, Listing B1–B3).

## Layout

| File | Content | Paper |
|---|---|---|
| `mechanism/kpp/` | KPP source files | Table 2 |
| `mechanism/small_strato.yaml` | Cantera mechanism (8 species, 10 reactions) | Listing B1 |
| `configs/chapman_constant.yaml` | R1–R4 only (R5–R10 disabled), constant SUN = 1, 14 days | Listing B2 |
| `configs/full_constant.yaml` | R1–R10, constant SUN = 1, 14 days | — |
| `configs/full_diurnal.yaml` | R1–R10, idealized day/night cycle, 20 days | Listing B3 |
| `case.py` | declares the runs: the three configurations, the ensemble (20 members, initial [O3] log-spaced from 1e9 to 1e14 molec/cm3, 30 days), the output directory | — |
| `analysis.py` | the two analytical relations and the error statistics that the checks, Fig. 3 and the numbers of the paper share | Eq. of Sect. 3.2.1–3.2.2 |
| `run.py` | runs the three configurations, the ensemble and the analytical checks; exits non-zero when a check fails | Sect. 3.2 |
| `run_all.sh` | shell entry point for `run.py` | — |
| `output/` | simulation output (not committed) | Fig. 3 |

Each configuration is a configuration file of the runtime
(`cantera_runner/cantera_sim/config.py`); `python cantera_runner/cantera_sim.py
--config <file>` runs one of them alone. The ensemble takes
`configs/chapman_constant.yaml` and changes the initial [O3] and the duration.

## Run

```bash
bash cantera_runner/examples/small_strato/run_all.sh        # about two minutes, one core
python -m cantera_runner.examples.small_strato.run          # the same, from the repository root
pytest cantera_runner/tests/test_small_strato_analysis.py
```

Conditions: T = 270 K, air number density 8.12×10¹⁶ molec/cm3 (≈302 Pa,
≈3 hPa, ≈40 km), X(O2) = 0.209. Under diurnal forcing SUN follows a half sine
between 06:00 and 18:00 and is zero at night.

## What the checks give

Reference values of the paper's runs (Python 3.12, Cantera 3.2.0):

| Check | Result |
|---|---|
| Chapman steady state, 20 ensemble members after 30 days | [O3]ss = 2.52×10¹² molec/cm3; terminal error max 0.55 %, median 0.15 % |
| Chapman steady state, single 14-day run | 0.18 % |
| Leighton ratio at steady state, constant SUN | 4×10⁻¹⁰ % |
| NO/NO2 against the inverted Leighton ratio, diurnal, daytime (SUN ≥ 0.1) | mean 1.3 %, median 0.4 %, max 15.5 % |
| same, dawn and dusk (0.1 ≤ SUN < 0.3) | mean 6.0 %, max 15.5 % |
| same, near noon (SUN ≥ 0.9) | mean 0.09 %, max 0.22 % |

The deviations at dawn and dusk are those of the steady-state approximation
itself (the NO/NO2 partition lags the forcing), not of the integration.

## About the mechanism file

`mechanism/small_strato.yaml` is the file used in the paper. It differs from the raw
output of today's converter run on the same KPP files (`python
kpp_cantera_converter.py cantera_runner/examples/small_strato/mechanism/kpp/small_strato.kpp
-o <out.yaml>`) in three points:

- the raw output declares KPP's generic collider `M` and the product placeholder
  `PROD` as species; the paper file maps `M` to Cantera's bath gas;
- the raw output turns the catalytic row `O1D + M = O + M` into a three-body
  reaction with `efficiencies: {M: 1.0}, default-efficiency: 0.0`, whose rate is
  zero unless species `M` is given a mole fraction — in the paper file the
  reaction uses the total concentration;
- the raw output has empty element compositions, because `small_strato.spc`
  includes KPP's standard `atoms.kpp`, which is not part of this directory;
  the paper file carries the compositions.

Fig. 3 of the paper is drawn from `output/` by
`AtmoCantera_v1.0_GMD/scripts/archive.py redraw`, the redraw command of the
paper package.
