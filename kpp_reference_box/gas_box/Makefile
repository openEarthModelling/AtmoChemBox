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
# fullchem_AutoReduceFuncs.F90 / fullchem_HetStateFuncs.F90 are NOT linked:
# nothing in the gckpp_1480 + rate-law closure references them (Phase-0
# precedent; see the Task-4 report if that ever changes).
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

FC   = gfortran
FOPT = -cpp -O2 -ffree-line-length-none
LIBS =

GENSRC = gckpp_Precision.F90 gckpp_Parameters.F90 gckpp_Global.F90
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

ALLOBJ = $(GENOBJ) $(JACOBJ) $(FUNOBJ) $(UTLOBJ) $(LAOBJ) \
         $(INIOBJ) $(INTOBJ) $(MODOBJ) $(MAINOBJ)

all: exe

exe: $(ALLOBJ)
	$(FC) $(FOPT) $(ALLOBJ) $(LIBS) -o kpp_box_driver.exe

clean:
	rm -f *.o *.mod *.exe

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
                  gckpp_Parameters.o gckpp_Monitor.o
	$(FC) $(FOPT) -c $<

# kpp_box_driver USEs gckpp_Model (which pulls the whole closure); compile
# it after the object it needs exists.
gckpp_Model.o: gckpp_Model.F90 $(GENOBJ) $(FUNOBJ) $(INTOBJ) $(UTLOBJ) \
               $(JACOBJ) $(LAOBJ)
	$(FC) $(FOPT) -c $<
