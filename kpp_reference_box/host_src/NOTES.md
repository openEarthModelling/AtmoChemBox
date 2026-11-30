# GEOS-Chem 14.8.0 host closure (classic-pruned) — vendored copy

- Upstream repo: https://github.com/geoschem/geos-chem
- Upstream tag:  14.8.0 (clone git-describe: `14.8.0`)
- Extracted:     2026-11-02 by `kpp_reference_box/gen/extract_host_closure.py`
- Extraction source (READ-ONLY, not part of the build): `kpp_reference_box/geos_chem_src/` (shallow clone of the tag above)
- Files are byte-identical copies; the md5 table below pins every file. `tests/test_host_closure.py::test_closure_notes_md5` verifies the tree against this table.

## Closure definition

BFS over the USE/#include closure of the two KPP-side entry files (consumed from `origin_mechanisms/geoschem_14.8.0/fullchem/`, not vendored here):
- `fullchem_HetStateFuncs.F90` (MODULE fullchem_HetStateFuncs)
- `fullchem_SulfurChemFuncs.F90` (MODULE fullchem_SulfurChemFuncs)

29 vendored Fortran files (62118 lines total, incl. extras). The spec recon's worst-case estimate was 36 files; the difference is the KPP-side files it counted (entry files + gckpp_* + rateLawUtilFuncs), which the box already owns.

Documented extras beyond the seed USE-closure:
- `GeosUtil/pressure_mod.F90` — GET_PCENTER, needed by the phase-2 glue driver (Set_Kpp_GridBox_Values semantics; spec recon "known additional dependency")

## KPP-side modules excluded (the box has its own copies)

- `fullchem_ratelawfuncs`
- `gckpp_global`
- `gckpp_monitor`
- `gckpp_parameters`
- `gckpp_precision`
- `ratelawutilfuncs`

No host file in this closure hard-requires a module defined only under `KPP/` (the list above is the KPP-side set the BFS stepped over, all of them reached only through the two entry files).

## Unresolved externals (all inside #ifdef branches classic never takes)

Modules referenced but defined nowhere in the geos-chem tree:
- `cam_abortutils` — CESM shared infra (#ifdef MODEL_CESM branches)
- `cldj_cmn_mod` — Cloud-J external repo (classic links CloudJ_Core; absent from the geos-chem tree — see the FASTJX note below)
- `esmf` — ESMF (GCHP; #ifdef MAPL_ESMF / USE_ESMF branches)
- `mapl3g_generic` — MAPL3 (GCHP; #ifdef MAPL3 branches)
- `mapl_errorhandlingmod` — MAPL (GCHP; #ifdef MAPL_ESMF branches)
- `mapl_mod` — MAPL (GCHP; #ifdef MAPL_ESMF / MODEL_GEOS branches)
- `pflogger` — pflogger (GCHP; #ifdef MAPL_ESMF branches)
- `units` — CESM/CCPP shared infra (#ifdef MODEL_CESM branches)

Includes not present in the tree: `MAPL.h`, `MAPL_Generic.h`

These resolve only under `-DMAPL_ESMF` / `-DUSE_ESMF` / `-DMODEL_GEOS` / `-DMODEL_CESM`-style builds (or via the external Cloud-J repo the classic superproject links). None of those macros is defined here — see the compile-gate notes below.

## Compile gate (`kpp_reference_box/host_closure_check.sh`)

- Macro set: `-DFASTJX` is the only macro any closure FILE requires (plus the `-DUSE_REAL8` precision switch in the check script's FFLAGS — see the Precision bullet). Zero -D start errored on exactly one file: `Headers/phot_container_mod.F90` takes `USE Cldj_Cmn_Mod` unless FASTJX is defined — Cldj_Cmn_Mod is the Cloud-J external, absent from the geos-chem tree. `-DFASTJX` switches that single USE to the in-tree `Headers/CMN_FJX_MOD.F90`. The switch is inert for the box: the PhotContainer type is ifdef-free and `Init_Phot_Container` (the only FASTJX-sensitive routine) is never called. No other closure file references FASTJX.
- gckpp seam: `Headers/state_chm_mod.F90`, `Headers/state_diag_mod.F90` and `Headers/species_database_mod.F90` USE gckpp_Parameters / gckpp_Monitor at compile time (classic compiles Headers against KPP_FirstPass the same way). The check script therefore compiles the three gckpp modules from `kpp_reference_box/gckpp_1480/` (md5-gated, phase-1 artifact) into a private mod dir first; without that directory it falls back to tolerating ONLY `gckpp_*.mod`-missing failures.
- No config header ships: no closure file `#include`s anything outside `#ifdef MAPL_ESMF` branches (no `define.h` dependency; verified by the extraction BFS include scan).
- Precision: ~~NO `USE_REAL8` — fp stays 4-byte, which is exactly the classic 14.8.0 default (verified: neither the GCClassic superproject nor the geos-chem classic CMake path defines USE_REAL8 at tag 14.8.0).~~ **AMENDED 2026-11-03 (kpp-box Task 4, controller ruling)**: the claim above was wrong — the root-CMakeLists grep missed `CMakeScripts/GC-ConfigureClassic.cmake:56`, which sets `USE_REAL8 ON CACHE BOOL` (the classic-default include). Classic 14.8.0 compiles fp=8; the closure now carries `-DUSE_REAL8` (also required to link the Fortran het chain, whose host actuals go into `REAL(dp)` dummies). The .F90 files and the md5 table below are untouched.

## md5 table

<!-- machine-parsed by tests/test_host_closure.py: "<md5>  <relative path>" rows -->

6757dd11bdb18fd4fe633ad4c1e140fc  GeosUtil/error_mod.F90
e1e888589b7b192f77e43a3628665d5b  GeosUtil/henry_mod.F90
bd85e36e29e1a0d107d4052861627c5a  GeosUtil/julday_mod.F90
9a1ed4d8e91f209c4edbffe44ab35037  GeosUtil/pressure_mod.F90
440ce349e1dd86fec9e09de1afb46b52  GeosUtil/time_mod.F90
a76f7d7183bf090abcaa5f7ca13c42d2  GeosUtil/timers_mod.F90
cbe8d6d80e825cc5f2052c1576555fb7  Headers/CMN_FJX_MOD.F90
8d15756c898a518826c2f375931b5c1c  Headers/CMN_SIZE_mod.F90
7b4cd997465232c2b1217272da9c37ae  Headers/aermass_container_mod.F90
cccb37882a1f0ea2b1eec2829e4330ca  Headers/charpak_mod.F90
d5428db70de2853f5463c89f31247c2e  Headers/diaglist_mod.F90
9e25bdcf5bd0e828f345f409958e2b67  Headers/dictionary_m.F90
43f1bc931c1ac84e05a2b9242e3c0369  Headers/errcode_mod.F90
fb90863741f098846125348620c399a4  Headers/input_opt_mod.F90
5a2df12de57c69899657f682b81e2865  Headers/inquireMod.F90
cb300a20770220fb26f44aa9288548af  Headers/phot_container_mod.F90
0fa891c4582e65643f706b4438c700e1  Headers/physconstants.F90
77468603ba3a458123ccf9e3e462b204  Headers/precision_mod.F90
620c17973a82f8f401ca4dd430294846  Headers/qfyaml_mod.F90
1f6e7b474d93b2f676f53af4c1dcc21f  Headers/registry_mod.F90
d7d30cf2dfbfc218a8ba6230d5cf2573  Headers/registry_params_mod.F90
f4672094d4a78d7cbcee6a585793efd4  Headers/roundoff_mod.F90
b76f01efd8715950e0f43c030ab3e423  Headers/species_database_mod.F90
54c0bf0a85b28d9464d238c2cddf7a7a  Headers/species_mod.F90
87f54faeac5e06bfa7e641831e959b2c  Headers/state_chm_mod.F90
18cc82e32c242da66148742ddabd1bf9  Headers/state_diag_mod.F90
6fa5127f6809dcf09a4e9fa393a5eaae  Headers/state_grid_mod.F90
880b2d02bc963c679f2aa4e1331d330a  Headers/state_met_mod.F90
a28e672266f45c47f14b2ab26147722e  Headers/taggeddiaglist_mod.F90

