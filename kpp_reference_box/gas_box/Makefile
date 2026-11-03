#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# KPP reference box (Phase-1 Task 4) — gas-mode box build.
#
# Phase-0 driver/Makefile style: gfortran -cpp -O2, link the 13 generated
# gckpp_1480 objects + the two rate-law objects + the driver.  The build
# directory is assembled by build_phase1.sh (build_phase1/): gckpp_1480/*.F90,
# gas_box/{kpp_box_driver.F90,Makefile}, the three rate/shared files from
# origin_mechanisms/geoschem_14.8.0 (fullchem_RateLawFuncs.F90,
# rateLawUtilFuncs.F90 from the family root, commonIncludeVars.H — the
# gckpp_Global compile #includes it), run in-place:
#   srun -c 1 --mem=2G ./kpp_box_driver.exe gas ../gen <out.csv>
#
# -ffree-line-length-none: kpp_box_driver.F90 carries the 1352-char
# EXPECTED_TIMELINE_HEADER literal on ONE physical line (the Task-3 test
# regex captures a single quoted literal).
#
# fullchem_AutoReduceFuncs.F90 is NOT linked (nothing references it).
# Since phase-2 Task 4, fullchem_HetStateFuncs.F90 and
# fullchem_SulfurChemFuncs.F90 ARE staged and linked: the driver calls the
# real het chain per tick (fullChem_SetStateHet; fullchem_InitSulfurChem /
# ConvertAlkToEquiv / SulfurAqChem / SulfurCldChem) through the glue-built
# host state.  build_phase1.sh assemble_gas stages both from
# origin_mechanisms/geoschem_14.8.0/fullchem/.
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Host closure (phase-2 Task 2): every object under host/ (29 files, copied
# byte-faithful from the read-only origin_mechanisms/geoschem_14.8.0_host/
# tree by build_phase1.sh) is linked into kpp_box_driver.exe; since Task 4
# the het-mode driver calls into it every tick through the glue + the real
# chain, while gas-mode output stays byte-identical.  The closure carries
# its own flag set
# (HOSTOPT), NOT FOPT: it mirrors the Task-1 standalone compile gate
# (host_closure_check.sh) — macro set -DFASTJX (switches
# phot_container_mod's Cldj_Cmn_Mod USE to the in-tree CMN_FJX_MOD) plus
# -DUSE_REAL8 (controller ruling 2026-11-03: upstream
# GC-ConfigureClassic.cmake:56 defaults classic to fp=8, and the Fortran
# het chain passes host actuals into REAL(dp) dummies, which gfortran
# rejects at fp=4 — Task 1's "classic fp stays 4-byte" claim was an
# external-statement error), classic GNU set -std=legacy -fno-range-check
# at -O1.  Compile-order seam: the three
# files that USE gckpp modules (state_chm_mod / state_diag_mod /
# species_database_mod) get explicit prerequisites on gckpp_Parameters.o /
# gckpp_Monitor.o below — their .mod files must exist first; the rest of the
# host block orders module USEs the same way (a USE'd module's .o is a
# prerequisite, so its .mod is on disk when the user compiles).

FC   = gfortran
FOPT = -cpp -O2 -ffree-line-length-none
LIBS =

# Host closure flags (see header comment): -DFASTJX -DUSE_REAL8 (classic-
# default fp=8, ruling 2026-11-03), classic legacy semantics.
# -Ihost per the Task-2 brief (mods/includes under host/).
HOSTOPT = -cpp -DFASTJX -DUSE_REAL8 -std=legacy -ffree-line-length-none \
          -fno-range-check -O1 -Ihost

GENOBJ = gckpp_Precision.o  gckpp_Parameters.o    gckpp_Global.o

FUNSRC = gckpp_Function.F90
FUNOBJ = gckpp_Function.o

JACSRC = gckpp_JacobianSP.F90 gckpp_Jacobian.F90
JACOBJ = gckpp_JacobianSP.o    gckpp_Jacobian.o

UTLSRC = gckpp_Rates.F90 gckpp_Util.F90 gckpp_Monitor.F90 \
         fullchem_RateLawFuncs.F90 rateLawUtilFuncs.F90
UTLOBJ = gckpp_Rates.o   gckpp_Util.o   gckpp_Monitor.o \
         fullchem_RateLawFuncs.o rateLawUtilFuncs.o

LASRC  = gckpp_LinearAlgebra.F90
LAOBJ  = gckpp_LinearAlgebra.o

INISRC = gckpp_Initialize.F90
INIOBJ = gckpp_Initialize.o

INTSRC = gckpp_Integrator.F90
INTOBJ = gckpp_Integrator.o

MODOBJ = gckpp_Model.o

MAINSRC = kpp_box_driver.F90
MAINOBJ = kpp_box_driver.o

# Host closure sources (see header comment): the vendored 14.8.0 classic
# host tree under host/{GeosUtil,Headers}/ — compiled with HOSTOPT, linked
# but not yet called (Task 2).
HOSTSRC = host/GeosUtil/error_mod.F90 \
          host/GeosUtil/henry_mod.F90 \
          host/GeosUtil/julday_mod.F90 \
          host/GeosUtil/pressure_mod.F90 \
          host/GeosUtil/time_mod.F90 \
          host/GeosUtil/timers_mod.F90 \
          host/Headers/CMN_FJX_MOD.F90 \
          host/Headers/CMN_SIZE_mod.F90 \
          host/Headers/aermass_container_mod.F90 \
          host/Headers/charpak_mod.F90 \
          host/Headers/diaglist_mod.F90 \
          host/Headers/dictionary_m.F90 \
          host/Headers/errcode_mod.F90 \
          host/Headers/input_opt_mod.F90 \
          host/Headers/inquireMod.F90 \
          host/Headers/phot_container_mod.F90 \
          host/Headers/physconstants.F90 \
          host/Headers/precision_mod.F90 \
          host/Headers/qfyaml_mod.F90 \
          host/Headers/registry_mod.F90 \
          host/Headers/registry_params_mod.F90 \
          host/Headers/roundoff_mod.F90 \
          host/Headers/species_database_mod.F90 \
          host/Headers/species_mod.F90 \
          host/Headers/state_chm_mod.F90 \
          host/Headers/state_diag_mod.F90 \
          host/Headers/state_grid_mod.F90 \
          host/Headers/state_met_mod.F90 \
          host/Headers/taggeddiaglist_mod.F90
HOSTOBJ = $(HOSTSRC:.F90=.o)

# Link stub for the ONE closure external defined outside the vendored tree:
# error_mod's classic GEOS_CHEM_STOP branch calls CLEANUP (upstream home =
# GeosCore/cleanup.F90, outside the USE-closure).  See host_link_stubs.F90;
# compiled with the host flag set because it USEs host modules.
STUBOBJ = host_link_stubs.o

# Host-state glue (phase-2 Task 3): kpp_box_host_glue.F90 (module: real
# OptInput/MetState/ChmState construction + per-tick fill) and
# host_state_dump.F90 (pytest helper program).  Compiled with HOSTOPT — they
# USE host modules and the gckpp-seam mods, so the flag/macro set must match
# the closure's.  Since Task 4 the glue object joins ALLOBJ (the driver
# USEs it in het mode); the dump stays OUT of ALLOBJ — the default `make`
# builds only kpp_box_driver.exe.  The dump links the gckpp seam objects
# (Parameters/Monitor — USEd by the glue and state_chm_mod) + Precision +
# Global (the glue's HENRY_K0/CR fill since ruling C) + the host closure +
# the CLEANUP stub.
GLUEOBJ = kpp_box_host_glue.o
DUMPOBJ = host_state_dump.o

# Real het chain entry points (phase-2 Task 4): the two mechanism-side
# files the driver calls per tick (fullChem_SetStateHet;
# fullchem_InitSulfurChem / ConvertAlkToEquiv / SulfurAqChem /
# SulfurCldChem).  Compiled with FOPT like their mechanism-family siblings
# (fullchem_RateLawFuncs / rateLawUtilFuncs); prerequisites spell out the
# module-USE order across BOTH flag sets (host .mods + gckpp .mods).
HETSRC = fullchem_HetStateFuncs.F90 fullchem_SulfurChemFuncs.F90
HETOBJ = fullchem_HetStateFuncs.o   fullchem_SulfurChemFuncs.o

ALLOBJ = $(GENOBJ) $(JACOBJ) $(FUNOBJ) $(UTLOBJ) $(LAOBJ) \
         $(INIOBJ) $(INTOBJ) $(MODOBJ) $(MAINOBJ) $(HOSTOBJ) $(STUBOBJ) \
         $(GLUEOBJ) $(HETOBJ)

all: exe

exe: $(ALLOBJ)
	$(FC) $(FOPT) $(ALLOBJ) $(LIBS) -o kpp_box_driver.exe

# pytest helper target (tests/test_host_state_dump.py drives this): build
# host_state_dump.exe.  NOT part of `all` — a plain `make` keeps building
# only the box driver (the dump is staged by assemble_gas since Task 4
# but stays out of ALLOBJ).  The alias is .PHONY so make's built-in
# `%: %.o` link rule cannot chain host_state_dump.o into a stray binary.
.PHONY: host_state_dump
host_state_dump: host_state_dump.exe

# gckpp_Global.o since ruling C: the glue USEs it (HENRY_K0/HENRY_CR fill).
host_state_dump.exe: $(DUMPOBJ) $(GLUEOBJ) gckpp_Precision.o \
                     gckpp_Parameters.o gckpp_Global.o gckpp_Monitor.o \
                     $(HOSTOBJ) $(STUBOBJ)
	$(FC) $(HOSTOPT) $^ -o $@

# pytest helper target (phase-2 Task 5, tests/test_host_t0_parity.py):
# build t0_rate_check.exe — the t=0 rate-parity gate.  Read-compute-write
# (no Integrate): links the glue + the REAL het chain entry points
# (HETOBJ) + their rate-law deps, the gckpp seam (Parameters/Precision/
# Global [K_MT/K_CLD/K_MDL, met globals]/Monitor/Initialize) and the host
# closure.  NO integrator/Jacobian objects.  .PHONY for the same reason
# as host_state_dump above.
.PHONY: t0_rate_check
t0_rate_check: t0_rate_check.exe

t0_rate_check.exe: t0_rate_check.o $(GLUEOBJ) gckpp_Precision.o \
                   gckpp_Parameters.o gckpp_Global.o gckpp_Monitor.o \
                   gckpp_Initialize.o rateLawUtilFuncs.o \
                   fullchem_RateLawFuncs.o $(HETOBJ) $(HOSTOBJ) $(STUBOBJ)
	$(FC) $(HOSTOPT) $^ -o $@

# Pinned-state per-row het rate dump (deplete residual diagnostic,
# 2026-11-03): t0_rate_check's read-compute-write contract over a LIST of
# states (IC+pin at t=0 + every box_states.csv row at its own t), each one
# running the FULL hetd tick (chain + the SECOND Update_RCONST — het rows
# LIVE) and archiving RCONST(i) at the 121 het indices + the derived
# State_Het member table.  Adds gckpp_Rates.o to the t0_rate_check link
# set (Update_RCONST); NO integrator/Jacobian objects.
.PHONY: t0_hetrow_dump
t0_hetrow_dump: t0_hetrow_dump.exe

t0_hetrow_dump.exe: t0_hetrow_dump.o $(GLUEOBJ) gckpp_Precision.o \
                    gckpp_Parameters.o gckpp_Global.o gckpp_Monitor.o \
                    gckpp_Initialize.o gckpp_Rates.o rateLawUtilFuncs.o \
                    fullchem_RateLawFuncs.o $(HETOBJ) $(HOSTOBJ) $(STUBOBJ)
	$(FC) $(HOSTOPT) $^ -o $@

clean:
	rm -f *.o *.mod *.exe host/GeosUtil/*.o host/Headers/*.o

gckpp_Precision.o: gckpp_Precision.F90
	$(FC) $(FOPT) -c $<

gckpp_Parameters.o: gckpp_Parameters.F90 gckpp_Precision.o
	$(FC) $(FOPT) -c $<

gckpp_Monitor.o: gckpp_Monitor.F90 gckpp_Precision.o
	$(FC) $(FOPT) -c $<

gckpp_Global.o: gckpp_Global.F90 gckpp_Parameters.o gckpp_Precision.o \
                commonIncludeVars.H
	$(FC) $(FOPT) -c $<

rateLawUtilFuncs.o: rateLawUtilFuncs.F90 gckpp_Global.o
	$(FC) $(FOPT) -c $<

fullchem_RateLawFuncs.o: fullchem_RateLawFuncs.F90 rateLawUtilFuncs.o \
                         gckpp_Global.o gckpp_Parameters.o
	$(FC) $(FOPT) -c $<

gckpp_Rates.o: gckpp_Rates.F90 gckpp_Global.o gckpp_Parameters.o \
               fullchem_RateLawFuncs.o
	$(FC) $(FOPT) -c $<

gckpp_Function.o: gckpp_Function.F90 $(GENOBJ)
	$(FC) $(FOPT) -c $<

gckpp_JacobianSP.o: gckpp_JacobianSP.F90 $(GENOBJ)
	$(FC) $(FOPT) -c $<

gckpp_Jacobian.o: gckpp_Jacobian.F90 $(GENOBJ) gckpp_JacobianSP.o
	$(FC) $(FOPT) -c $<

gckpp_LinearAlgebra.o: gckpp_LinearAlgebra.F90 $(GENOBJ) gckpp_JacobianSP.o
	$(FC) $(FOPT) -c $<

gckpp_Util.o: gckpp_Util.F90 $(GENOBJ) gckpp_Monitor.o
	$(FC) $(FOPT) -c $<

gckpp_Initialize.o: gckpp_Initialize.F90 $(GENOBJ)
	$(FC) $(FOPT) -c $<

gckpp_Integrator.o: gckpp_Integrator.F90 $(GENOBJ) gckpp_Function.o \
                    gckpp_LinearAlgebra.o gckpp_Util.o gckpp_Rates.o \
                    gckpp_Jacobian.o
	$(FC) $(FOPT) -c $<

kpp_box_driver.o: kpp_box_driver.F90 gckpp_Model.o gckpp_Initialize.o \
                  gckpp_Integrator.o gckpp_Rates.o gckpp_Global.o \
                  gckpp_Parameters.o gckpp_Monitor.o \
                  kpp_box_host_glue.o fullchem_HetStateFuncs.o \
                  fullchem_SulfurChemFuncs.o host/Headers/state_chm_mod.o \
                  host/Headers/errcode_mod.o
	$(FC) $(FOPT) -c $<

# Real het chain entry points (phase-2 Task 4; see the HETOBJ comment):
# module USEs span the host closure (ErrCode/Input_Opt/PhysConstants/
# Precision/Species/State_Chm/State_Diag/State_Grid/State_Met, Henry_Mod,
# Time_Mod) and the gckpp seam (Parameters/Precision/Global,
# rateLawUtilFuncs, fullchem_RateLawFuncs).
fullchem_HetStateFuncs.o: fullchem_HetStateFuncs.F90 \
        host/Headers/errcode_mod.o host/Headers/input_opt_mod.o \
        host/Headers/physconstants.o host/Headers/precision_mod.o \
        host/Headers/species_mod.o host/Headers/state_chm_mod.o \
        host/Headers/state_met_mod.o host/GeosUtil/henry_mod.o \
        gckpp_Parameters.o gckpp_Precision.o gckpp_Global.o \
        rateLawUtilFuncs.o
	$(FC) $(FOPT) -c $<

fullchem_SulfurChemFuncs.o: fullchem_SulfurChemFuncs.F90 \
        host/GeosUtil/error_mod.o host/GeosUtil/time_mod.o \
        host/Headers/errcode_mod.o host/Headers/input_opt_mod.o \
        host/Headers/physconstants.o host/Headers/precision_mod.o \
        host/Headers/species_mod.o host/Headers/state_chm_mod.o \
        host/Headers/state_diag_mod.o host/Headers/state_grid_mod.o \
        host/Headers/state_met_mod.o \
        gckpp_Parameters.o gckpp_Precision.o gckpp_Global.o \
        rateLawUtilFuncs.o fullchem_RateLawFuncs.o
	$(FC) $(FOPT) -c $<

# kpp_box_driver USEs gckpp_Model (which pulls the whole closure); compile
# it after the object it needs exists.
gckpp_Model.o: gckpp_Model.F90 $(GENOBJ) $(FUNOBJ) $(INTOBJ) $(UTLOBJ) \
               $(JACOBJ) $(LAOBJ)
	$(FC) $(FOPT) -c $<

# Host closure: one recipe for all 29 files (own flags), with the module
# USE-order made explicit below — every host .o lists the closure objects
# whose .mod it needs, and the three gckpp-seam files (state_chm_mod /
# state_diag_mod / species_database_mod USE gckpp_Parameters / gckpp_Monitor)
# also list the gckpp objects, which mirrors the FULL-mode pre-pass of
# host_closure_check.sh inside the real build's dependency graph.
host/%.o: host/%.F90
	$(FC) $(HOSTOPT) -c $< -o $@

host_link_stubs.o: host_link_stubs.F90 host/Headers/errcode_mod.o \
                   host/Headers/input_opt_mod.o
	$(FC) $(HOSTOPT) -c $<

# Host-state glue (phase-2 Task 3; see the GLUEOBJ comment): the glue module
# USEs the gckpp seam (Parameters/Monitor via state_chm_mod, plus its own
# NSPEC/SPC_NAMES/dp), the host mods it drives, and the constants modules.
kpp_box_host_glue.o: kpp_box_host_glue.F90 \
        host/Headers/CMN_SIZE_mod.o host/Headers/errcode_mod.o \
        host/Headers/input_opt_mod.o host/Headers/physconstants.o \
        host/Headers/precision_mod.o host/Headers/state_chm_mod.o \
        host/Headers/state_diag_mod.o host/Headers/state_grid_mod.o \
        host/Headers/state_met_mod.o host/Headers/taggeddiaglist_mod.o \
        gckpp_Parameters.o gckpp_Global.o gckpp_Monitor.o gckpp_Precision.o
	$(FC) $(HOSTOPT) -c $<

host_state_dump.o: host_state_dump.F90 kpp_box_host_glue.o \
        host/Headers/state_chm_mod.o gckpp_Parameters.o gckpp_Precision.o
	$(FC) $(HOSTOPT) -c $<

# t=0 rate-parity program (phase-2 Task 5): USEs the gckpp seam
# (Global/Parameters/Monitor/Initialize), the glue, and the two real het
# chain modules (which bring the host closure mods with them).
t0_rate_check.o: t0_rate_check.F90 kpp_box_host_glue.o \
        fullchem_HetStateFuncs.o fullchem_SulfurChemFuncs.o \
        host/Headers/state_chm_mod.o gckpp_Parameters.o gckpp_Precision.o \
        gckpp_Global.o gckpp_Monitor.o gckpp_Initialize.o
	$(FC) $(HOSTOPT) -c $<

# pinned-state per-row het rate dump (see the t0_hetrow_dump.exe comment):
# the t0_rate_check USE set + gckpp_Rates (Update_RCONST).
t0_hetrow_dump.o: t0_hetrow_dump.F90 kpp_box_host_glue.o \
        fullchem_HetStateFuncs.o fullchem_SulfurChemFuncs.o \
        host/Headers/state_chm_mod.o gckpp_Parameters.o gckpp_Precision.o \
        gckpp_Global.o gckpp_Monitor.o gckpp_Initialize.o gckpp_Rates.o
	$(FC) $(HOSTOPT) -c $<

host/GeosUtil/error_mod.o: host/GeosUtil/timers_mod.o \
        host/Headers/charpak_mod.o host/Headers/errcode_mod.o \
        host/Headers/input_opt_mod.o host/Headers/precision_mod.o

host/GeosUtil/julday_mod.o: host/Headers/precision_mod.o

host/GeosUtil/pressure_mod.o: host/GeosUtil/error_mod.o \
        host/Headers/errcode_mod.o host/Headers/input_opt_mod.o \
        host/Headers/precision_mod.o host/Headers/state_grid_mod.o \
        host/Headers/state_met_mod.o

host/GeosUtil/time_mod.o: host/GeosUtil/julday_mod.o \
        host/Headers/charpak_mod.o host/Headers/errcode_mod.o \
        host/Headers/input_opt_mod.o host/Headers/precision_mod.o \
        host/Headers/state_grid_mod.o

host/GeosUtil/timers_mod.o: host/Headers/errcode_mod.o \
        host/Headers/input_opt_mod.o host/Headers/inquireMod.o \
        host/Headers/precision_mod.o

host/Headers/CMN_FJX_MOD.o: host/Headers/errcode_mod.o \
        host/Headers/input_opt_mod.o host/Headers/precision_mod.o \
        host/Headers/state_grid_mod.o

host/Headers/aermass_container_mod.o: host/Headers/CMN_SIZE_mod.o \
        host/Headers/errcode_mod.o host/Headers/input_opt_mod.o \
        host/Headers/precision_mod.o host/Headers/state_grid_mod.o

host/Headers/diaglist_mod.o: host/Headers/charpak_mod.o \
        host/Headers/errcode_mod.o host/Headers/inquireMod.o \
        host/Headers/precision_mod.o host/Headers/qfyaml_mod.o

host/Headers/errcode_mod.o: host/Headers/charpak_mod.o

host/Headers/input_opt_mod.o: host/Headers/errcode_mod.o \
        host/Headers/precision_mod.o

host/Headers/phot_container_mod.o: host/Headers/CMN_FJX_MOD.o \
        host/Headers/CMN_SIZE_mod.o host/Headers/errcode_mod.o \
        host/Headers/input_opt_mod.o host/Headers/precision_mod.o \
        host/Headers/state_grid_mod.o

host/Headers/physconstants.o: host/Headers/precision_mod.o

host/Headers/registry_mod.o: host/Headers/charpak_mod.o \
        host/Headers/dictionary_m.o host/Headers/errcode_mod.o \
        host/Headers/input_opt_mod.o host/Headers/precision_mod.o \
        host/Headers/registry_params_mod.o

host/Headers/registry_params_mod.o: host/Headers/precision_mod.o

host/Headers/roundoff_mod.o: host/Headers/precision_mod.o

# gckpp seam: species_database_mod USEs GcKpp_Monitor + GcKpp_Parameters.
host/Headers/species_database_mod.o: host/Headers/errcode_mod.o \
        host/Headers/input_opt_mod.o host/Headers/precision_mod.o \
        host/Headers/qfyaml_mod.o host/Headers/roundoff_mod.o \
        host/Headers/species_mod.o \
        gckpp_Parameters.o gckpp_Monitor.o

host/Headers/species_mod.o: host/Headers/errcode_mod.o \
        host/Headers/input_opt_mod.o host/Headers/precision_mod.o

# gckpp seam: state_chm_mod USEs GcKpp_Parameters (NSPEC/nFam) and
# GcKpp_Monitor (Fam_Names).
host/Headers/state_chm_mod.o: host/Headers/CMN_SIZE_mod.o \
        host/Headers/aermass_container_mod.o host/Headers/charpak_mod.o \
        host/Headers/dictionary_m.o host/Headers/errcode_mod.o \
        host/Headers/input_opt_mod.o host/Headers/phot_container_mod.o \
        host/Headers/physconstants.o host/Headers/precision_mod.o \
        host/Headers/registry_mod.o host/Headers/registry_params_mod.o \
        host/Headers/species_database_mod.o host/Headers/species_mod.o \
        host/Headers/state_grid_mod.o host/Headers/taggeddiaglist_mod.o \
        gckpp_Parameters.o gckpp_Monitor.o

# gckpp seam: state_diag_mod USEs gckpp_Parameters (NREACT).
host/Headers/state_diag_mod.o: host/Headers/CMN_SIZE_mod.o \
        host/Headers/charpak_mod.o host/Headers/diaglist_mod.o \
        host/Headers/dictionary_m.o host/Headers/errcode_mod.o \
        host/Headers/input_opt_mod.o host/Headers/precision_mod.o \
        host/Headers/registry_mod.o host/Headers/registry_params_mod.o \
        host/Headers/species_mod.o host/Headers/state_chm_mod.o \
        host/Headers/state_grid_mod.o host/Headers/taggeddiaglist_mod.o \
        gckpp_Parameters.o

host/Headers/state_grid_mod.o: host/Headers/dictionary_m.o \
        host/Headers/errcode_mod.o host/Headers/input_opt_mod.o \
        host/Headers/precision_mod.o host/Headers/registry_mod.o \
        host/Headers/registry_params_mod.o

host/Headers/state_met_mod.o: host/Headers/CMN_SIZE_mod.o \
        host/Headers/charpak_mod.o host/Headers/dictionary_m.o \
        host/Headers/errcode_mod.o host/Headers/input_opt_mod.o \
        host/Headers/precision_mod.o host/Headers/registry_mod.o \
        host/Headers/registry_params_mod.o host/Headers/state_grid_mod.o

host/Headers/taggeddiaglist_mod.o: host/Headers/charpak_mod.o \
        host/Headers/diaglist_mod.o host/Headers/errcode_mod.o \
        host/Headers/precision_mod.o
