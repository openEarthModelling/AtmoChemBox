# Numerical comparison with KPP (Sect. 3.3)

This example runs the MCM v3.3.1 isoprene subset in an idealised diurnal
box. Both paths start from the [same KPP input](../../../origin_mechanisms/mcm_v3.3.1/).
KPP 3.5.0 generates Fortran code with RODAS-3. AtmoCantera uses Cantera
3.2.0 for kinetics and concentration derivatives and CVODE/BDF with a
sparse direct solver for the concentration equations.

## Run from the repository root

The [paper package](../../../AtmoCantera_v1.0_GMD/README.md) includes the
checkpoints. Its `numbers` and `figures` commands work without a Fortran
compiler. A fresh simulation requires Linux, gfortran and a built KPP
3.5.0 distribution. Keep the KPP executable in its original bin directory
so that KPP can find its templates.

```bash
uv venv --python 3.11 .venv
uv pip install --python .venv/bin/python -r AtmoCantera_v1.0_GMD/requirements-mcm.txt
export KPP=/path/to/KPP-3.5.0/bin/kpp
bash AtmoCantera_v1.0_GMD/reproduce.sh mcm .venv/bin/python
```

The command prints the new run directory under this example's ignored
`output/`. To select a different, unused directory without comparing to
the archive, run `bash cantera_runner/examples/mcm_diurnal/run_all.sh
.venv/bin/python build/my-mcm-run`. KPP generation, Fortran compilation,
YAML conversion and rate checks run once per new directory.

## Conditions and numerical checks

- Temperature is 298.15 K, pressure 101325 Pa and total air number density
  is fixed. Water and O₂ mole fractions are 0.01 and 0.2079. N₂ is the
  residual bath gas. The 610 trace species evolve without emissions,
  dilution, wall loss or observational constraints. Mixing ratios use wet ppbv.
- Both solvers interpolate the cosine of the solar zenith angle on the
  same 60 s grid at 35° N with zero solar declination. Each channel uses
  its MCM parameters at solver time. Photolysis is zero at night. Both
  use relative tolerance 1e-10, absolute tolerance 1e-9 ppbv and a 600 s
  maximum internal step.
- `build.py` stages the original inputs and couples solar forcing, the
  stage concentrations for RO₂ and N₂, and buffered checkpoints to KPP.
  `cantera_box.py` keeps the raw YAML and prepares a separate benchmark
  file. It changes reaction 1's default third-body efficiency to zero and
  evaluates 111 falloff expressions at the prescribed temperature and air
  density. The resulting rates are specific to these conditions.
- `benchmark.py` checks species and reaction identifiers, sums split
  channels by KPP reaction number, and compares instantaneous fluxes
  and photolysis at five matched states. Diagnostic tables go to `audit/`.

## What the paper uses

`run_ensemble.py` samples O₃, NO, NO₂, isoprene and CO by Latin hypercube
(seed 20261208). Both solvers run each of 32 initial conditions from local
midnight for 72 h. Each `ensemble/lhs-*/{kpp,atmo}/checkpoint_states.csv`
contains hours 1–24, 48 and 72. Figure 4 uses only 03:00, 09:00, 15:00 and
21:00 on the first day. `scenario.TARGETS` lists the isomers summed for
ISOPOOH and IEPOX. `report.py` computes all 1024 concentration pairs
before the display floor of 1e-9 ppbv is applied. CO varies in the design
but does not appear in the initial-condition panel.

The timing case uses 40, 0.2, 1, 2 and 100 ppbv, respectively. In
`continuous_timing.py` five trials alternate KPP and AtmoCantera on a
single logical CPU. The solvers buffer checkpoints through 30 days.
Section 4.1 takes the median of the five first-day `integration_s`
values per solver in `timing/*/checkpoints.csv`. Integration includes
rate evaluation, solar interpolation, Jacobians and solves. It excludes
loading, initialisation, grid construction and final file output. The
archive preserves the original measurements. New wall times vary by host.
