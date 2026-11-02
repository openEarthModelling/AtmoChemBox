PROGRAM kpp_box_driver
  !
  ! KPP reference-box driver — Phase-1 Task 4 (gas mode) + Task 5 (het mode).
  !
  ! Self-compute KPP/Fortran box for the GEOS-Chem 14.8.0 fullchem mechanism
  ! (gckpp_1480/, KPP 3.5.0 generated: NSPEC=362, NREACT=1067), driven on the
  ! SAME 60 s refresh grid as the frozen Julia ChemMechSim reference run:
  !
  !   per 60 s tick : [het only] read the scenario/timeline.csv row for t ->
  !                   fill SUNCOS/RELHUM/TEMP/NUMDEN/H2O + every State_Het
  !                   column the eqn-called het functions read -> re-pin the
  !                   9 option-B educt species to their prescribed constants
  !                   -> fill K_MT (SulfurChemFuncs transcription) and copy
  !                   the K_CLD(1:6)/K_MDL fallback columns;
  !                   then (both modes) read the slot_j_60s.csv row for t ->
  !                   PHOTOL(1:177); CALL Update_RCONST(C); [gas only] zero
  !                   the heterogeneous RCONST rows (gen/het_rconst.idx, flat
  !                   form of the census.json het_rconst list);
  !                   Integrate(t, t+60) with het rows LIVE in het mode.
  !   per 600 s     : write one CSV row of all NSPEC species.
  !
  ! Gas mode is a CONSTANT box (fixed T/P/NUMDEN/H2O, photolysis is the only
  ! time-varying input); het mode is scenario-driven off the Task-3 export
  ! (timeline values dumped from the very scenario construction the frozen
  ! Julia het reference run used).  In both modes the output is the 4-day
  ! state CSV (577 rows: t=0 initial state after IC load + every 600 s
  ! through 345600) that Task 6 plots against the frozen Julia references
  ! (julia_runner/output/data/geoschem_fullchem_{tuvx,het}_1480/).
  !
  ! Usage:
  !   ./kpp_box_driver.exe <mode> <gen_dir> <out_csv> [t_end_s] [atol_mult]
  !
  !     mode       'gas' | 'het' (IC switches ic_<mode>_kpp.csv; het also
  !                consumes gen/scenario/timeline.csv + gen/educt_pin_kpp.csv)
  !     gen_dir    kpp_reference_box/gen — species_table.csv, slot_j_60s.csv,
  !                ic_<mode>_kpp.csv, het_rconst.idx; gen/scenario/timeline.csv
  !                is VALIDATED against EXPECTED_TIMELINE_HEADER when present
  !                in gas mode (gas does not consume it — the check guards
  !                drift) and REQUIRED in het mode (the per-tick scenario)
  !     out_csv    output state CSV (t_s,<SPC_NAMES in KPP index order>,
  !                %.6e molec/cm3)
  !     t_end_s    horizon in seconds; default 345600 (4 days).  The ATOL
  !                sensitivity sub-run uses 21600 (6 h).
  !     atol_mult  multiplier on the pinned ATOL (default 1.0; the
  !                sensitivity sub-run passes 10.0)
  !
  ! All inputs are FLAT files (Fortran never parses JSON): het_rconst.idx is
  ! derived from gen/census.json by build_phase1.sh (line 1 = count, then one
  ! reaction index per line), and the timeline's 147 columns are indexed BY
  ! NAME at init against the byte-gated header (unknown or missing column ->
  ! loud abort; see build_timeline_index).
  !
  ! Heterogeneous rows in gas mode: State_Het is left at its static zero
  ! initialization (gfortran zeroes non-initialized module variables; the
  ! Phase-0 Beijing smoke ran the same linkage this way), TurnOffHetRates is
  ! set .false. per the plan, and the het RCONST rows are overwritten with 0
  ! AFTER Update_RCONST and BEFORE Integrate.  With zeroed State_Het an
  ! individual het function may produce NaN/Inf — harmless: the value never
  ! survives into RCONST (no -ffpe-trap; gfortran default does not trap),
  ! and check_het_inert() below verifies at t=0 that every het row that
  ! Update_RCONST computes is EXACTLY zero, so the integrator's internal
  ! Update_RCONST calls (ICNTRL(15) default) recompute the same zeros.
  !
  ! Heterogeneous rows in het mode: State_Het + met are refreshed from the
  ! timeline row BEFORE the educt pin and K fills, the 9 option-B educt
  ! species (SALAAL/SALCAL/SALACL/SALCCL/BrSALA/BrSALC/HCl/HBr/H2O —
  ! reservoirs external to the gas ODE in GEOS-Chem's box semantics, which
  ! the Julia reference prescribes via HetScenario.educt_conc) are re-pinned
  ! to their constants every tick, K_MT is transcribed from
  ! fullchem_SulfurChemFuncs.F90:220-303 (data source rerouted to
  ! State_Het%xArea/xRadi — the Julia-exported timeline columns standing
  ! in for State_Chm%WetAeroArea/AeroRadi, the same surfaces the Julia
  ! GeosKMT reads (common.jl:204); NOT a copy fullChem_SetStateHet
  ! performs: :188 fills xArea with the DRY AeroArea and the WetAeroArea
  ! copy at :191 lands in H%wetArea — only the xRadi half :189 is the
  ! same member), K_CLD(1:6)/K_MDL are copied from the Julia-exported
  ! fallback columns (their fills live inside the unbuildable SET_SO2 /
  ! Cloud_CH2O_MDL closure), and the het RCONST rows are left LIVE.  Pin
  ! order per tick: State_Het + met fill -> educt pin -> K_MT/K_CLD/K_MDL
  ! fill -> Update_RCONST(C) -> Integrate (60 s zero-order hold, the same
  ! grid the Julia layer refreshes on; K_MT's gates read the live,
  ! just-pinned C exactly as GEOS-Chem's once-per-timestep SulfurAqChem
  ! does).  The educt species evolve within each 60 s step and re-pin at
  ! the next — their output values are post-step, small drift is expected
  ! and correct under ZOH.
  !
  USE gckpp_Model
  USE gckpp_Initialize, ONLY: Initialize
  ! Ars_L1k/kIIR1Ltd for the K_MT transcription (also reachable through
  ! the gckpp_Model -> gckpp_Rates -> fullchem_RateLawFuncs USE chain;
  ! USEd directly so the dependency is visible at the driver).
  USE rateLawUtilFuncs, ONLY: Ars_L1k, kIIR1Ltd

  IMPLICIT NONE

  !~~~ File units
  INTEGER, PARAMETER :: LU_SPEC = 10   ! species_table.csv
  INTEGER, PARAMETER :: LU_IC   = 11   ! ic_<mode>_kpp.csv
  INTEGER, PARAMETER :: LU_SLOT = 12   ! slot_j_60s.csv (stays open)
  INTEGER, PARAMETER :: LU_HET  = 13   ! het_rconst.idx
  INTEGER, PARAMETER :: LU_TL   = 14   ! scenario/timeline.csv (het: rows)
  INTEGER, PARAMETER :: LU_EDU  = 15   ! educt_pin_kpp.csv (het only)
  INTEGER, PARAMETER :: LU_OUT  = 20   ! output state CSV

  !~~~ Grid constants (single source: the 60 s refresh grid of the reference)
  INTEGER, PARAMETER :: NSLOT      = 177    ! slot_j_60s.csv slot columns
  INTEGER, PARAMETER :: DT_TICK_S  = 60     ! refresh/integration grid [s]
  INTEGER, PARAMETER :: DT_OUT_S   = 600    ! output grid [s]
  INTEGER, PARAMETER :: T_END_DEF_S = 345600 ! default horizon = 4 days [s]
  INTEGER, PARAMETER :: MAX_HET_IDX = 256    ! het_rconst.idx capacity

  !~~~ Pinned scenario constants — the constant gas box of the frozen Julia
  !    reference run (geoschem_fullchem_tuvx_1480, diurnal).  Values are the
  !    literals the run side exported into gen/scenario/timeline.csv (Task 3):
  !    temp/numden are constant columns; h2o is the t=0 state value.
  !    numden == het_box.jl T0=298.0 K, P0=101325 Pa,
  !    C_AIR*6.022140857e23/1e6 with C_AIR=P0/(R_GAS*T0), R_GAS=8.31446.
  !    (NOT 298.15 K / 2.46e19: the reference run's own constants win.)
  REAL(dp), PARAMETER :: BOX_TEMP   = 298.0_dp
  REAL(dp), PARAMETER :: BOX_NUMDEN = 2.4627323169656582e19_dp
  !    h2o == the H2O species IC (species_table/ic_gas_kpp row 'H2O'), i.e.
  !    the t=0 state H2O of the reference run; the global H2O is read ONLY by
  !    heterogeneous rate functions in the generated Update_RCONST (gas rows
  !    take H2O through the evolving species C(ind_H2O)), so this pin is
  !    inert in gas mode but keeps the value honest for the Task-5 het mode.
  REAL(dp), PARAMETER :: BOX_H2O    = 2.955278732757439e17_dp
  !    RELHUM/SUNCOS: NO gas-mode constants — every reader of these two
  !    globals is a heterogeneous rate function (the rh>=35 / rh>=50 gates,
  !    Gam_HO2's humidity form, the SUNCOS>0 gate in Gam_HO2's cloud twin;
  !    fullchem_RateLawFuncs.F90:1211/:1232/:1257/:1282/:1307/:2927/:3446-
  !    :3447/:3542/:3569/:3593), and every one of those k's scales on a
  !    zeroed State_Het quantity in gas mode (xArea/aLiq/KHETI_SLA = 0 ->
  !    exact 0 — the t=0 check_het_inert pass re-proves it every run).  Gas
  !    mode therefore leaves them at 0; het mode fills BOTH from the
  !    timeline per tick (t=0 row: relhum=75.0, suncos=-0.45208332990700967
  !    — the diurnal shape's pre-dawn anchor).

  !~~~ Solver tolerances (plan contract):
  !    ATOL = 6.02214076e5 molec/cm3 == the Julia reference abstol 1e-12
  !    mol/m3 x ODE_X 6.02214076e17 (6.02214076e23 molec/mol / 1e6 cm3/m3;
  !    1e-12 x 6.02214076e17 = 6.02214076e5).  RTOL = 1e-6.
  REAL(dp), PARAMETER :: BOX_ATOL = 6.02214076e5_dp
  REAL(dp), PARAMETER :: BOX_RTOL = 1.0e-6_dp

  !~~~ GEOS-Chem physical constants for the derived-temperature globals
  !    (physconsts.F90 values; FOUR_R_T/FOUR_RGASLATM_T/EIGHT_RSTARG_T are
  !    read only by heterogeneous gamma functions — zeroed rows in gas mode).
  REAL(dp), PARAMETER :: RGASLATM_L = 8.2057e-2_dp  ! L atm / (mol K)
  REAL(dp), PARAMETER :: RSTARG_L   = 8.3145e0_dp   ! J / (mol K)

  !~~~ Byte contract with the Task-3 export: the single-source timeline
  !    header (147 columns), == KPP_TIMELINE_HEADER in
  !    julia_runner/drivers/het_box.jl (tests/test_kpp_phase1_export.py::
  !    test_timeline_header_single_source byte-compares the two literals).
  !    Single physical line by necessity: the test regex captures one quoted
  !    literal beginning at the parameter name, with the equals sign hugging
  !    the opening quote (no space) so that pattern can match.  Do NOT quote
  !    the regex or spell the name next to an equals-sign/quote pair in any
  !    earlier comment — the pattern would match the comment instead.
  !    (compile with -ffree-line-length-none)
  CHARACTER(LEN=*), PARAMETER :: EXPECTED_TIMELINE_HEADER='t_s,suncos,relhum,temp,numden,h2o,natSurface,stratBox,aClArea,aClRadi,aClVol,aIce,aLiq,aWater_1,aWater_2,Br_conc_Cld,Br_conc_SSA,Br_conc_SSC,Br_over_Cl_Cld,Br_over_Cl_SSA,Br_over_Cl_SSC,Cl_conc_Cld,Cl_conc_SSA,Cl_conc_SSC,cldFr,clearFr,frac_Br_CldA,frac_Br_CldC,frac_Br_CldG,frac_Cl_CldA,frac_Cl_CldC,frac_Cl_CldG,frac_HSO3_aq,frac_SALACL,frac_SO3_aq,gamma_HO2,gamma_SO2_TMI,gamma_SO2_H2O2,gamma_SO2_O3,gamma_SO2_NO2,gamma_SO2_CH2O,KaqHMS,KaqHMS2,HBr_theta,HCl_theta,H_conc_LCl,H_conc_SSA,H_conc_SSC,HNO3_theta,HSO3_aq,SO3_aq,HSO3m,SO3mm,TSO3_aq,H_plus,KHETI_SLA_1,KHETI_SLA_2,KHETI_SLA_3,KHETI_SLA_4,KHETI_SLA_5,KHETI_SLA_6,KHETI_SLA_7,KHETI_SLA_8,KHETI_SLA_9,KHETI_SLA_10,KHETI_SLA_11,HSO4_molal,NO3_molal,SO4_molal,pHCloud,pHSSA_1,pHSSA_2,OMOC_POA,OMOC_OPOA,rIce,rLiq,f_Acid_SSA,f_Acid_SSC,f_Alk_SSA,f_Alk_SSC,SSA_is_Alk,SSA_is_Acid,SSC_is_Alk,SSC_is_Acid,xArea_1,xArea_2,xArea_3,xArea_4,xArea_5,xArea_6,xArea_7,xArea_8,xArea_9,xArea_10,xArea_11,xArea_12,xArea_13,xArea_14,xH2O_1,xH2O_2,xH2O_3,xH2O_4,xH2O_5,xH2O_6,xH2O_7,xH2O_8,xH2O_9,xH2O_10,xH2O_11,xH2O_12,xH2O_13,xH2O_14,xRadi_1,xRadi_2,xRadi_3,xRadi_4,xRadi_5,xRadi_6,xRadi_7,xRadi_8,xRadi_9,xRadi_10,xRadi_11,xRadi_12,xRadi_13,xRadi_14,xVol_1,xVol_2,xVol_3,xVol_4,xVol_5,xVol_6,xVol_7,xVol_8,xVol_9,xVol_10,xVol_11,xVol_12,xVol_13,xVol_14,k_cld_1,k_cld_2,k_cld_3,k_cld_4,k_cld_5,k_cld_6,k_mdl'

  !~~~ Arguments / state
  CHARACTER(LEN=64)  :: mode
  CHARACTER(LEN=512) :: gen_dir, out_csv, path
  ! (line: long enough for the slot_j header ~1.6 kB and the 1.35 kB
  !  timeline header — '(A)' reads truncate to the variable length)
  CHARACTER(LEN=2048) :: line
  CHARACTER(LEN=64)  :: arg
  INTEGER  :: nargs, t_end_s, ios, i, k, ntick, nrow, nhet, idx
  INTEGER  :: het_idx(MAX_HET_IDX)
  INTEGER  :: ICNTRL(20), ISTATUS(20), IERR
  REAL(dp) :: RCNTRL(20), RSTATE(20)
  ! (mw_val: a local `mw` would collide with the use-associated MW(NSPEC)
  !  array from gckpp_Global — Fortran is case-insensitive)
  REAL(dp) :: atol_mult, trow, t, mw_val, val, TIN, TOUT
  CHARACTER(LEN=64) :: nm, ic_name
  LOGICAL  :: exist

  !~~~ Het mode (Task 5)
  LOGICAL  :: is_het = .false.
  !
  ! Timeline column contract.  The header is byte-gated against
  ! EXPECTED_TIMELINE_HEADER (single source with the Julia export's
  ! KPP_TIMELINE_HEADER), and build_timeline_index() resolves every column
  ! BY NAME into tl_col(slot) at init: an unknown header name, a duplicate,
  ! or an unconsumed canonical slot aborts loudly.  The canonical slots are
  ! the EXPECTED_TIMELINE_HEADER order (T_* constants below; array groups
  ! carry a base slot + 1-based element offset).
  INTEGER, PARAMETER :: NTL_COL = 147   ! timeline columns (byte contract)
  INTEGER, PARAMETER :: MAX_EDUCT = 16  ! educt_pin_kpp.csv capacity
  ! met + t
  INTEGER, PARAMETER :: T_T=1, T_SUNCOS=2, T_RELHUM=3, T_TEMP=4, &
                        T_NUMDEN=5, T_H2O=6
  ! State_Het scalars / logicals (Fortran HetState member names)
  INTEGER, PARAMETER :: T_NATSURFACE=7, T_STRATBOX=8, T_ACLAREA=9, &
                        T_ACLRADI=10, T_ACLVOL=11, T_AICE=12, T_ALIQ=13, &
                        T_AWATER=14          ! aWater(1:2)      base
  INTEGER, PARAMETER :: T_BR_CONC_CLD=16, T_BR_CONC_SSA=17, T_BR_CONC_SSC=18
  INTEGER, PARAMETER :: T_BR_OVER_CL_CLD=19, T_BR_OVER_CL_SSA=20, &
                        T_BR_OVER_CL_SSC=21
  INTEGER, PARAMETER :: T_CL_CONC_CLD=22, T_CL_CONC_SSA=23, T_CL_CONC_SSC=24
  INTEGER, PARAMETER :: T_CLDFR=25, T_CLEARFR=26
  INTEGER, PARAMETER :: T_FRAC_BR_CLDA=27, T_FRAC_BR_CLDC=28, T_FRAC_BR_CLDG=29
  INTEGER, PARAMETER :: T_FRAC_CL_CLDA=30, T_FRAC_CL_CLDC=31, T_FRAC_CL_CLDG=32
  INTEGER, PARAMETER :: T_FRAC_HSO3_AQ=33, T_FRAC_SALACL=34, T_FRAC_SO3_AQ=35
  INTEGER, PARAMETER :: T_GAMMA_HO2=36, T_GAMMA_SO2_TMI=37, &
                        T_GAMMA_SO2_H2O2=38, T_GAMMA_SO2_O3=39, &
                        T_GAMMA_SO2_NO2=40, T_GAMMA_SO2_CH2O=41
  INTEGER, PARAMETER :: T_KAQHMS=42, T_KAQHMS2=43
  INTEGER, PARAMETER :: T_HBR_THETA=44, T_HCL_THETA=45
  INTEGER, PARAMETER :: T_H_CONC_LCL=46, T_H_CONC_SSA=47, T_H_CONC_SSC=48
  INTEGER, PARAMETER :: T_HNO3_THETA=49
  INTEGER, PARAMETER :: T_HSO3_AQ=50, T_SO3_AQ=51, T_HSO3M=52, T_SO3MM=53, &
                        T_TSO3_AQ=54, T_H_PLUS=55
  INTEGER, PARAMETER :: T_KHETI_SLA=56   ! KHETI_SLA(1:11) base
  INTEGER, PARAMETER :: T_HSO4_MOLAL=67, T_NO3_MOLAL=68, T_SO4_MOLAL=69
  INTEGER, PARAMETER :: T_PHCLOUD=70, T_PHSSA=71   ! pHSSA(1:2) base
  INTEGER, PARAMETER :: T_OMOC_POA=73, T_OMOC_OPOA=74, T_RICE=75, T_RLIQ=76
  INTEGER, PARAMETER :: T_F_ACID_SSA=77, T_F_ACID_SSC=78, &
                        T_F_ALK_SSA=79, T_F_ALK_SSC=80
  INTEGER, PARAMETER :: T_SSA_IS_ALK=81, T_SSA_IS_ACID=82, &
                        T_SSC_IS_ALK=83, T_SSC_IS_ACID=84
  INTEGER, PARAMETER :: T_XAREA=85       ! xArea(1:14)      base
  INTEGER, PARAMETER :: T_XH2O=99        ! xH2O(1:14)       base
  INTEGER, PARAMETER :: T_XRADI=113      ! xRadi(1:14)      base
  INTEGER, PARAMETER :: T_XVOL=127       ! xVol(1:14)       base
  INTEGER, PARAMETER :: T_K_CLD=141      ! k_cld_1..6       base
  INTEGER, PARAMETER :: T_K_MDL=147
  !
  CHARACTER(LEN=32) :: tl_canon(NTL_COL)  ! canonical names (EXPECTED order)
  CHARACTER(LEN=32) :: tl_name            ! one header token
  INTEGER :: tl_col(NTL_COL) = 0          ! canonical slot -> header column
  INTEGER :: ncol_tl = 0
  REAL(dp) :: rowbuf(NTL_COL)             ! one timeline row, header order
  !
  ! Educt pin table (gen/educt_pin_kpp.csv — the scenario's option-B
  ! prescribed educt constants, KPP index order)
  INTEGER  :: n_educt = 0
  INTEGER  :: educt_idx(MAX_EDUCT)
  REAL(dp) :: educt_val(MAX_EDUCT)

  !------------------------------------------------------------------------
  ! 0. Arguments + mode dispatch
  !------------------------------------------------------------------------
  nargs = COMMAND_ARGUMENT_COUNT()
  IF (nargs < 3) THEN
     PRINT *, 'usage: kpp_box_driver.exe <gas|het> <gen_dir> <out_csv> '// &
              '[t_end_s] [atol_mult]'
     STOP 1
  ENDIF
  CALL GET_COMMAND_ARGUMENT(1, mode)
  CALL GET_COMMAND_ARGUMENT(2, gen_dir)
  CALL GET_COMMAND_ARGUMENT(3, out_csv)
  t_end_s   = T_END_DEF_S
  atol_mult = 1.0_dp
  IF (nargs >= 4) THEN
     CALL GET_COMMAND_ARGUMENT(4, arg)
     READ(arg,*,iostat=ios) t_end_s
     IF (ios /= 0) THEN
        PRINT *, 'ERROR: bad t_end_s argument: ', TRIM(arg)
        STOP 1
     ENDIF
  ENDIF
  IF (nargs >= 5) THEN
     CALL GET_COMMAND_ARGUMENT(5, arg)
     READ(arg,*,iostat=ios) atol_mult
     IF (ios /= 0) THEN
        PRINT *, 'ERROR: bad atol_mult argument: ', TRIM(arg)
        STOP 1
     ENDIF
  ENDIF
  IF (MOD(t_end_s, DT_TICK_S) /= 0 .OR. MOD(t_end_s, DT_OUT_S) /= 0 &
       .OR. t_end_s <= 0) THEN
     PRINT *, 'ERROR: t_end_s must be a positive multiple of both ', &
              DT_TICK_S, ' and ', DT_OUT_S, ' — got ', t_end_s
     STOP 1
  ENDIF

  SELECT CASE (TRIM(mode))
  CASE ('gas')
     ! gas mode: everything this task needs is set below
  CASE ('het')
     ! het mode (Task 5): IC switches to ic_het_kpp.csv (the path below
     ! already derives it from <mode>), the constant met fill becomes
     ! per-tick timeline.csv rows, the 9 educt species re-pin every tick,
     ! K_MT/K_CLD/K_MDL fill before Update_RCONST, and the het RCONST rows
     ! stay LIVE (no zeroing).  The tick loop, table plumbing and output
     ! writer are shared with gas mode.
     is_het = .true.
  CASE DEFAULT
     PRINT *, 'ERROR: unknown mode: ', TRIM(mode), ' (expected gas|het)'
     STOP 1
  END SELECT
  WRITE(*,'(A)') 'kpp_box_driver: mode=' // TRIM(mode) // &
                 ' gen_dir=' // TRIM(gen_dir)
  WRITE(*,'(A,I0,A,ES9.2)') '  horizon = ', t_end_s, ' s; atol_mult = ', &
                            atol_mult

  !------------------------------------------------------------------------
  ! 1. Species table -> MW / SR_MW (some het rate laws read SR_MW/MW)
  !------------------------------------------------------------------------
  path = TRIM(gen_dir) // '/species_table.csv'
  INQUIRE(FILE=TRIM(path), EXIST=exist)
  IF (.NOT. exist) THEN
     PRINT *, 'ERROR: species table missing: ', TRIM(path)
     STOP 1
  ENDIF
  OPEN(LU_SPEC, FILE=TRIM(path), STATUS='old', ACTION='read', IOSTAT=ios)
  IF (ios /= 0) THEN
     PRINT *, 'ERROR: cannot open ', TRIM(path); STOP 1
  ENDIF
  READ(LU_SPEC,'(A)') line  ! header: kpp_index,kpp_name,mw_g
  DO i = 1, NSPEC
     READ(LU_SPEC,*,IOSTAT=ios) idx, nm, mw_val
     IF (ios /= 0) THEN
        PRINT *, 'ERROR: species_table.csv: bad row ', i; STOP 1
     ENDIF
     IF (idx /= i) THEN
        PRINT *, 'ERROR: species_table.csv: row ', i, ' carries kpp_index ', idx
        STOP 1
     ENDIF
     IF (TRIM(nm) /= TRIM(SPC_NAMES(i))) THEN
        PRINT *, 'ERROR: species_table.csv name drift at index ', i, ': ', &
                 TRIM(nm), ' vs gckpp_Monitor ', TRIM(SPC_NAMES(i))
        STOP 1
     ENDIF
     MW(i)    = mw_val
     SR_MW(i) = SQRT(mw_val)
  ENDDO
  READ(LU_SPEC,'(A)',IOSTAT=ios) line
  IF (ios == 0) THEN
     PRINT *, 'ERROR: species_table.csv has more than NSPEC=', NSPEC, ' rows'
     STOP 1
  ENDIF
  CLOSE(LU_SPEC)
  WRITE(*,'(A,I0,A)') '  species table: ', NSPEC, ' rows -> MW/SR_MW filled'

  !------------------------------------------------------------------------
  ! 2. Heterogeneous RCONST index table (flat form of census het_rconst)
  !------------------------------------------------------------------------
  path = TRIM(gen_dir) // '/het_rconst.idx'
  INQUIRE(FILE=TRIM(path), EXIST=exist)
  IF (.NOT. exist) THEN
     PRINT *, 'ERROR: het index file missing: ', TRIM(path), &
              ' (build_phase1.sh derives it from census.json)'
     STOP 1
  ENDIF
  OPEN(LU_HET, FILE=TRIM(path), STATUS='old', ACTION='read', IOSTAT=ios)
  IF (ios /= 0) THEN
     PRINT *, 'ERROR: cannot open ', TRIM(path); STOP 1
  ENDIF
  READ(LU_HET,*,IOSTAT=ios) nhet
  IF (ios /= 0 .OR. nhet < 1 .OR. nhet > MAX_HET_IDX) THEN
     PRINT *, 'ERROR: het_rconst.idx: bad count line'; STOP 1
  ENDIF
  DO i = 1, nhet
     READ(LU_HET,*,IOSTAT=ios) idx
     IF (ios /= 0) THEN
        PRINT *, 'ERROR: het_rconst.idx: missing index ', i; STOP 1
     ENDIF
     IF (idx < 1 .OR. idx > NREACT) THEN
        PRINT *, 'ERROR: het_rconst.idx: index ', idx, &
                 ' outside 1..NREACT=', NREACT
        STOP 1
     ENDIF
     het_idx(i) = idx
  ENDDO
  CLOSE(LU_HET)
  IF (is_het) THEN
     WRITE(*,'(A,I0,A)') '  het rows: ', nhet, ' (LIVE — fed from the timeline)'
  ELSE
     WRITE(*,'(A,I0,A)') '  het rows: ', nhet, &
          ' (zeroed after every Update_RCONST)'
  ENDIF

  !------------------------------------------------------------------------
  ! 3. Scenario globals (gas mode: constant box; het mode: first tick fills)
  !------------------------------------------------------------------------
  ! Gas mode pins the constant met here; het mode defers EVERYTHING to the
  ! per-tick timeline fill (Initialize() reads no met global, so leaving
  ! TEMP=0 here is safe — the first het_tick_fill runs before any
  ! Update_RCONST).  Fixed State_Het members are set in both modes.
  IF (.NOT. is_het) THEN
     CALL fill_met_globals(BOX_TEMP, BOX_NUMDEN, BOX_H2O, 0.0_dp, 0.0_dp)
  ENDIF
  State_Het%TurnOffHetRates = .false.   ! plan contract (both modes)
  State_Het%AVO = 6.022140857e23_dp     ! fixed State_Het members the driver
  State_Het%PI  = 3.14159265358979d0    !   sets once at init (not scenario)

  !------------------------------------------------------------------------
  ! 4. Initial concentrations + solver setup
  !------------------------------------------------------------------------
  ! Initialize() sets the constant rate coefficients KPP factors out of
  ! Update_RCONST (RCONST(128), RCONST(737)) and zeroes C — call it BEFORE
  ! loading the IC (it would wipe C otherwise).  Without the optional
  ! PassiveSpc_ATOL_Threshold every variable species is non-passive, i.e.
  ! auto-reduce stays inert.
  CALL Initialize()

  path = TRIM(gen_dir) // '/ic_' // TRIM(mode) // '_kpp.csv'
  INQUIRE(FILE=TRIM(path), EXIST=exist)
  IF (.NOT. exist) THEN
     PRINT *, 'ERROR: IC file missing: ', TRIM(path)
     STOP 1
  ENDIF
  OPEN(LU_IC, FILE=TRIM(path), STATUS='old', ACTION='read', IOSTAT=ios)
  IF (ios /= 0) THEN
     PRINT *, 'ERROR: cannot open ', TRIM(path); STOP 1
  ENDIF
  READ(LU_IC,'(A)') line  ! header: kpp_index,kpp_name,value
  C = 0.0_dp
  DO i = 1, NSPEC
     READ(LU_IC,*,IOSTAT=ios) idx, ic_name, val
     IF (ios /= 0) THEN
        PRINT *, 'ERROR: IC file bad row ', i; STOP 1
     ENDIF
     IF (idx /= i) THEN
        PRINT *, 'ERROR: IC file row ', i, ' carries kpp_index ', idx
        STOP 1
     ENDIF
     IF (TRIM(ic_name) /= TRIM(SPC_NAMES(i))) THEN
        PRINT *, 'ERROR: IC name drift at index ', i, ': ', TRIM(ic_name)
        STOP 1
     ENDIF
     C(i) = val
  ENDDO
  READ(LU_IC,'(A)',IOSTAT=ios) line
  IF (ios == 0) THEN
     PRINT *, 'ERROR: IC file has more than NSPEC=', NSPEC, ' rows'
     STOP 1
  ENDIF
  CLOSE(LU_IC)
  WRITE(*,'(A)') '  IC loaded (KPP index order, molec/cm3)'

  ATOL = BOX_ATOL * atol_mult   ! ATOL(NVAR) — Jacobian/integrator side
  RTOL = BOX_RTOL

  !------------------------------------------------------------------------
  ! 5. Slot-J table (open + header check)
  !------------------------------------------------------------------------
  path = TRIM(gen_dir) // '/slot_j_60s.csv'
  INQUIRE(FILE=TRIM(path), EXIST=exist)
  IF (.NOT. exist) THEN
     PRINT *, 'ERROR: slot-J table missing: ', TRIM(path)
     STOP 1
  ENDIF
  OPEN(LU_SLOT, FILE=TRIM(path), STATUS='old', ACTION='read', IOSTAT=ios)
  IF (ios /= 0) THEN
     PRINT *, 'ERROR: cannot open ', TRIM(path); STOP 1
  ENDIF
  READ(LU_SLOT,'(A)') line
  IF (INDEX(TRIM(line), 't_s,slot_1,') /= 1) THEN
     PRINT *, 'ERROR: slot_j_60s.csv header must start t_s,slot_1,...'
     STOP 1
  ENDIF
  nrow = 0
  DO i = 1, LEN_TRIM(line)
     IF (line(i:i) == ',') nrow = nrow + 1
  ENDDO
  IF (nrow /= NSLOT) THEN
     PRINT *, 'ERROR: slot_j_60s.csv header has ', nrow, ' commas, want ', &
              NSLOT, ' (slot_1..slot_', NSLOT, ')'
     STOP 1
  ENDIF
  PHOTOL = 0.0_dp            ! slots 178..200 stay 0 (unmapped channels)
  WRITE(*,'(A,I0,A)') '  slot-J table open: ', NSLOT, ' slot columns'

  !------------------------------------------------------------------------
  ! 6. Timeline (het: REQUIRED, header byte-gate + per-column name index,
  !    unit stays open for the tick rows; gas: validate-when-present only)
  !------------------------------------------------------------------------
  path = TRIM(gen_dir) // '/scenario/timeline.csv'
  INQUIRE(FILE=TRIM(path), EXIST=exist)
  IF (is_het .AND. .NOT. exist) THEN
     PRINT *, 'ERROR: het mode needs the scenario timeline: ', TRIM(path), &
              ' missing (bash kpp_reference_box/build_phase1.sh export)'
     STOP 1
  ENDIF
  IF (exist) THEN
     OPEN(LU_TL, FILE=TRIM(path), STATUS='old', ACTION='read', IOSTAT=ios)
     IF (ios /= 0) THEN
        PRINT *, 'ERROR: cannot open ', TRIM(path); STOP 1
     ENDIF
     READ(LU_TL,'(A)') line
     IF (TRIM(line) /= EXPECTED_TIMELINE_HEADER) THEN
        PRINT *, 'ERROR: scenario/timeline.csv header does not match '// &
                 'EXPECTED_TIMELINE_HEADER (drift between the Task-3 '// &
                 'export and this driver)'
        STOP 1
     ENDIF
     IF (is_het) THEN
        CALL build_timeline_index(line)
        WRITE(*,'(A,I0,A)') '  timeline.csv open: ', NTL_COL, &
             ' columns name-indexed (het rows live)'
     ELSE
        CLOSE(LU_TL)
        WRITE(*,'(A)') '  timeline.csv header validated (147 columns)'
     ENDIF
  ELSE
     WRITE(*,'(A)') '  timeline.csv absent — header check skipped'
  ENDIF

  !------------------------------------------------------------------------
  ! 6b. Educt pin table (het only): kpp_index,kpp_name,value — the 9
  !     option-B educt constants, re-applied to C every tick BEFORE the
  !     K fills / Update_RCONST
  !------------------------------------------------------------------------
  IF (is_het) THEN
     path = TRIM(gen_dir) // '/educt_pin_kpp.csv'
     INQUIRE(FILE=TRIM(path), EXIST=exist)
     IF (.NOT. exist) THEN
        PRINT *, 'ERROR: het mode needs the educt pin table: ', TRIM(path), &
                 ' missing (bash kpp_reference_box/build_phase1.sh export)'
        STOP 1
     ENDIF
     OPEN(LU_EDU, FILE=TRIM(path), STATUS='old', ACTION='read', IOSTAT=ios)
     IF (ios /= 0) THEN
        PRINT *, 'ERROR: cannot open ', TRIM(path); STOP 1
     ENDIF
     READ(LU_EDU,'(A)') line  ! header: kpp_index,kpp_name,value
     DO
        READ(LU_EDU,*,IOSTAT=ios) idx, nm, val
        IF (ios /= 0) EXIT   ! EOF ends the table
        IF (idx < 1 .OR. idx > NSPEC) THEN
           PRINT *, 'ERROR: educt_pin_kpp.csv index ', idx, &
                    ' outside 1..NSPEC=', NSPEC; STOP 1
        ENDIF
        IF (TRIM(nm) /= TRIM(SPC_NAMES(idx))) THEN
           PRINT *, 'ERROR: educt_pin_kpp.csv name drift at index ', idx, &
                    ': ', TRIM(nm), ' vs gckpp_Monitor ', &
                    TRIM(SPC_NAMES(idx))
           STOP 1
        ENDIF
        n_educt = n_educt + 1
        IF (n_educt > MAX_EDUCT) THEN
           PRINT *, 'ERROR: educt_pin_kpp.csv exceeds MAX_EDUCT=', MAX_EDUCT
           STOP 1
        ENDIF
        educt_idx(n_educt) = idx
        educt_val(n_educt) = val
     ENDDO
     CLOSE(LU_EDU)
     IF (n_educt /= 9) THEN
        PRINT *, 'ERROR: educt_pin_kpp.csv carries ', n_educt, &
                 ' rows, want 9 (the option-B educt set of the frozen '// &
                 'het reference export)'
        STOP 1
     ENDIF
     WRITE(*,'(A,I0,A)') '  educt pin table: ', n_educt, &
          ' species re-pinned per tick before the K fills'
  ENDIF

  !------------------------------------------------------------------------
  ! 7. Output file + t=0 state row (IC after loading, before integration)
  !------------------------------------------------------------------------
  OPEN(LU_OUT, FILE=TRIM(out_csv), STATUS='replace', ACTION='write', &
       IOSTAT=ios)
  IF (ios /= 0) THEN
     PRINT *, 'ERROR: cannot open output ', TRIM(out_csv); STOP 1
  ENDIF
  WRITE(LU_OUT,'(A)',ADVANCE='no') 't_s'
  DO i = 1, NSPEC
     WRITE(LU_OUT,'(A)',ADVANCE='no') ',' // TRIM(SPC_NAMES(i))
  ENDDO
  WRITE(LU_OUT,'(A)') ''
  CALL write_state_row(0)

  !------------------------------------------------------------------------
  ! 8. Tick loop
  !    gas: slot row -> PHOTOL -> Update_RCONST -> zero het -> Integrate
  !    het : timeline row (met + State_Het -> educt pin -> K_MT/K_CLD/
  !          K_MDL fill) -> slot row -> PHOTOL -> Update_RCONST (het rows
  !          LIVE) -> Integrate
  !------------------------------------------------------------------------
  ICNTRL = 0        ! zero-defaulted (Phase-0 precedent; auto-reduce inert)
  RCNTRL = 0.0_dp   ! -> integrator defaults: Rodas3, internal Update_* on
  ntick  = t_end_s / DT_TICK_S
  DO k = 0, ntick - 1
     t = REAL(k * DT_TICK_S, dp)

     IF (is_het) CALL het_tick_fill(t)

     READ(LU_SLOT,*,IOSTAT=ios) trow, PHOTOL(1:NSLOT)
     IF (ios /= 0) THEN
        PRINT *, 'ERROR: slot_j_60s.csv: read failed at t = ', t; STOP 1
     ENDIF
     IF (trow /= t) THEN
        PRINT *, 'ERROR: slot_j_60s.csv: row time ', trow, ' != tick ', t
        STOP 1
     ENDIF

     CALL Update_RCONST(C)
     IF (.NOT. is_het .AND. k == 0) CALL check_het_inert()
     IF (.NOT. is_het) THEN
        DO i = 1, nhet
           RCONST(het_idx(i)) = 0.0_dp
        ENDDO
     ENDIF

     TIN  = t
     TOUT = t + REAL(DT_TICK_S, dp)
     CALL Integrate( TIN, TOUT, ICNTRL, RCNTRL, ISTATUS, RSTATE, IERR )
     ! KPP convention: IERR=1 success, IERR<0 failure (kpp_standalone
     ! precedent checks IERR < 0)
     IF (IERR < 0) THEN
        PRINT *, 'ERROR: Integrate returned IERR=', IERR, ' at t=', t
        STOP 1
     ENDIF

     IF (MOD(NINT(TOUT), DT_OUT_S) == 0) CALL write_state_row(NINT(TOUT))
     IF (MOD(NINT(TOUT), 86400) == 0) THEN
        WRITE(*,'(A,I0,A)') '  t = ', NINT(TOUT), ' s integrated'
     ENDIF
  ENDDO
  IF (is_het) CALL check_het_final_state()
  IF (is_het) CLOSE(LU_TL)
  CLOSE(LU_SLOT)
  CLOSE(LU_OUT)

  WRITE(*,'(A,I0,A,I0,A)') 'kpp_box_driver: done — ', &
       t_end_s / DT_OUT_S + 1, ' state rows over ', t_end_s, ' s'
  WRITE(*,'(A)') 'DRIVER COMPLETE'

CONTAINS

  !~~~ Het-mode helpers (Task 5) — column index, per-tick fill, final check

  SUBROUTINE split_csv(str, names, n)
    ! Split a comma-delimited header line into trimmed tokens.
    CHARACTER(LEN=*), INTENT(IN)  :: str
    CHARACTER(LEN=*), INTENT(OUT) :: names(:)
    INTEGER, INTENT(OUT)          :: n
    INTEGER :: a, b
    n = 0
    a = 1
    DO b = 1, LEN_TRIM(str) + 1
       IF (b > LEN_TRIM(str) .OR. str(b:b) == ',') THEN
          IF (b > a) THEN
             n = n + 1
             IF (n <= SIZE(names)) names(n) = ADJUSTL(str(a:b-1))
          ENDIF
          a = b + 1
       ENDIF
    ENDDO
  END SUBROUTINE split_csv

  SUBROUTINE build_timeline_index(header_line)
    ! Resolve every timeline column BY NAME at init (never by position):
    ! the canonical names come from EXPECTED_TIMELINE_HEADER itself (single
    ! source), the header's own tokens are matched against them one by one.
    ! Hard-fail contract: unknown header column -> abort with the name;
    ! duplicate -> abort; any canonical slot left unconsumed -> abort.
    CHARACTER(LEN=*), INTENT(IN) :: header_line
    CHARACTER(LEN=32) :: hname(NTL_COL)
    INTEGER :: p, s, found, ncanon
    CALL split_csv(EXPECTED_TIMELINE_HEADER, tl_canon, ncanon)
    IF (ncanon /= NTL_COL) THEN
       PRINT *, 'ERROR: EXPECTED_TIMELINE_HEADER splits into ', ncanon, &
                ' names, want ', NTL_COL; STOP 1
    ENDIF
    CALL split_csv(header_line, hname, ncol_tl)
    IF (ncol_tl /= NTL_COL) THEN
       PRINT *, 'ERROR: timeline header has ', ncol_tl, ' columns, want ', &
                NTL_COL; STOP 1
    ENDIF
    DO p = 1, ncol_tl
       found = 0
       DO s = 1, NTL_COL
          IF (TRIM(hname(p)) == TRIM(tl_canon(s))) THEN
             found = s
             EXIT
          ENDIF
       ENDDO
       IF (found == 0) THEN
          PRINT *, 'ERROR: timeline column ', TRIM(hname(p)), &
                   ' is not a known column (no met/State_Het/K mapping)'
          STOP 1
       ENDIF
       IF (tl_col(found) /= 0) THEN
          PRINT *, 'ERROR: timeline column ', TRIM(hname(p)), &
                   ' appears more than once'; STOP 1
       ENDIF
       tl_col(found) = p
    ENDDO
    DO s = 1, NTL_COL
       IF (tl_col(s) == 0) THEN
          PRINT *, 'ERROR: expected timeline column ', TRIM(tl_canon(s)), &
                   ' is missing from the header'; STOP 1
       ENDIF
    ENDDO
  END SUBROUTINE build_timeline_index

  REAL(dp) FUNCTION tl(slot)
    ! One canonical-slot timeline value from the current row buffer.
    INTEGER, INTENT(IN) :: slot
    tl = rowbuf(tl_col(slot))
  END FUNCTION tl

  SUBROUTINE het_tick_fill(t)
    ! Per-tick het-mode fill (60 s zero-order hold, the grid the Julia
    ! layer refreshes on): read the timeline row for t, fill the met
    ! globals + every State_Het column, re-pin the option-B educts, then
    ! fill K_MT (transcription) and copy the K_CLD/K_MDL fallback columns.
    ! Runs BEFORE the slot-J read / Update_RCONST / Integrate.
    REAL(dp), INTENT(IN) :: t
    INTEGER :: j
    !
    READ(LU_TL,*,IOSTAT=ios) rowbuf(1:ncol_tl)
    IF (ios /= 0) THEN
       PRINT *, 'ERROR: timeline.csv: read failed at t = ', t; STOP 1
    ENDIF
    IF (rowbuf(tl_col(T_T)) /= t) THEN
       PRINT *, 'ERROR: timeline.csv: row time ', rowbuf(tl_col(T_T)), &
                ' != tick ', t
       STOP 1
    ENDIF
    !
    ! ---- (1) met globals (the timeline temp drives every derived form) ---
    CALL fill_met_globals(tl(T_TEMP), tl(T_NUMDEN), tl(T_H2O), &
                          tl(T_RELHUM), tl(T_SUNCOS))
    !
    ! ---- (2) State_Het — the 134 timeline State_Het columns, canonical
    !          order (== the Julia KPP_STATEHET_COLS dump order); each
    !          line names its column so the mapping audits line-by-line.
    !          Logical columns are exported as 0.0/1.0 reals.
    State_Het%natSurface     = tl(T_NATSURFACE)  /= 0.0_dp
    State_Het%stratBox       = tl(T_STRATBOX)    /= 0.0_dp
    State_Het%aClArea        = tl(T_ACLAREA)
    State_Het%aClRadi        = tl(T_ACLRADI)
    State_Het%aClVol         = tl(T_ACLVOL)
    State_Het%aIce           = tl(T_AICE)
    State_Het%aLiq           = tl(T_ALIQ)
    State_Het%aWater(1)      = tl(T_AWATER)
    State_Het%aWater(2)      = tl(T_AWATER + 1)
    State_Het%Br_conc_Cld    = tl(T_BR_CONC_CLD)
    State_Het%Br_conc_SSA    = tl(T_BR_CONC_SSA)
    State_Het%Br_conc_SSC    = tl(T_BR_CONC_SSC)
    State_Het%Br_over_Cl_Cld = tl(T_BR_OVER_CL_CLD)
    State_Het%Br_over_Cl_SSA = tl(T_BR_OVER_CL_SSA)
    State_Het%Br_over_Cl_SSC = tl(T_BR_OVER_CL_SSC)
    State_Het%Cl_conc_Cld    = tl(T_CL_CONC_CLD)
    State_Het%Cl_conc_SSA    = tl(T_CL_CONC_SSA)
    State_Het%Cl_conc_SSC    = tl(T_CL_CONC_SSC)
    State_Het%cldFr          = tl(T_CLDFR)
    State_Het%clearFr        = tl(T_CLEARFR)
    State_Het%frac_Br_CldA   = tl(T_FRAC_BR_CLDA)
    State_Het%frac_Br_CldC   = tl(T_FRAC_BR_CLDC)
    State_Het%frac_Br_CldG   = tl(T_FRAC_BR_CLDG)
    State_Het%frac_Cl_CldA   = tl(T_FRAC_CL_CLDA)
    State_Het%frac_Cl_CldC   = tl(T_FRAC_CL_CLDC)
    State_Het%frac_Cl_CldG   = tl(T_FRAC_CL_CLDG)
    State_Het%frac_HSO3_aq   = tl(T_FRAC_HSO3_AQ)
    State_Het%frac_SALACL    = tl(T_FRAC_SALACL)
    State_Het%frac_SO3_aq    = tl(T_FRAC_SO3_AQ)
    State_Het%gamma_HO2      = tl(T_GAMMA_HO2)
    State_Het%gamma_SO2_TMI  = tl(T_GAMMA_SO2_TMI)
    State_Het%gamma_SO2_H2O2 = tl(T_GAMMA_SO2_H2O2)
    State_Het%gamma_SO2_O3   = tl(T_GAMMA_SO2_O3)
    State_Het%gamma_SO2_NO2  = tl(T_GAMMA_SO2_NO2)
    State_Het%gamma_SO2_CH2O = tl(T_GAMMA_SO2_CH2O)
    State_Het%KaqHMS         = tl(T_KAQHMS)
    State_Het%KaqHMS2        = tl(T_KAQHMS2)
    State_Het%HBr_theta      = tl(T_HBR_THETA)
    State_Het%HCl_theta      = tl(T_HCL_THETA)
    State_Het%H_conc_LCl     = tl(T_H_CONC_LCL)
    State_Het%H_conc_SSA     = tl(T_H_CONC_SSA)
    State_Het%H_conc_SSC     = tl(T_H_CONC_SSC)
    State_Het%HNO3_theta     = tl(T_HNO3_THETA)
    State_Het%HSO3_aq        = tl(T_HSO3_AQ)
    State_Het%SO3_aq         = tl(T_SO3_AQ)
    State_Het%HSO3m          = tl(T_HSO3M)
    State_Het%SO3mm          = tl(T_SO3MM)
    State_Het%TSO3_aq        = tl(T_TSO3_AQ)
    State_Het%H_plus         = tl(T_H_PLUS)
    DO j = 1, 11
       State_Het%KHETI_SLA(j) = tl(T_KHETI_SLA + j - 1)
    ENDDO
    State_Het%HSO4_molal     = tl(T_HSO4_MOLAL)
    State_Het%NO3_molal      = tl(T_NO3_MOLAL)
    State_Het%SO4_molal      = tl(T_SO4_MOLAL)
    State_Het%pHCloud        = tl(T_PHCLOUD)
    State_Het%pHSSA(1)       = tl(T_PHSSA)
    State_Het%pHSSA(2)       = tl(T_PHSSA + 1)
    State_Het%OMOC_POA       = tl(T_OMOC_POA)
    State_Het%OMOC_OPOA      = tl(T_OMOC_OPOA)
    State_Het%rIce           = tl(T_RICE)
    State_Het%rLiq           = tl(T_RLIQ)
    State_Het%f_Acid_SSA     = tl(T_F_ACID_SSA)
    State_Het%f_Acid_SSC     = tl(T_F_ACID_SSC)
    State_Het%f_Alk_SSA      = tl(T_F_ALK_SSA)
    State_Het%f_Alk_SSC      = tl(T_F_ALK_SSC)
    State_Het%SSA_is_Alk     = tl(T_SSA_IS_ALK)  /= 0.0_dp
    State_Het%SSA_is_Acid    = tl(T_SSA_IS_ACID) /= 0.0_dp
    State_Het%SSC_is_Alk     = tl(T_SSC_IS_ALK)  /= 0.0_dp
    State_Het%SSC_is_Acid    = tl(T_SSC_IS_ACID) /= 0.0_dp
    DO j = 1, 14
       State_Het%xArea(j) = tl(T_XAREA + j - 1)
       State_Het%xH2O(j)  = tl(T_XH2O  + j - 1)
       State_Het%xRadi(j) = tl(T_XRADI + j - 1)
       State_Het%xVol(j)  = tl(T_XVOL  + j - 1)
    ENDDO
    !
    ! ---- (3) option-B educt pin: reset the 9 prescribed educts to their
    !          constants BEFORE any K fill / Update_RCONST (their
    !          consumption within the 60 s step is the ZOH drift the
    !          reference semantics accepts; the pin is what feeds the
    !          K_MT gates and the kII folds, exactly GEOS-Chem's
    !          external-reservoir box semantics)
    DO j = 1, n_educt
       C(educt_idx(j)) = educt_val(j)
    ENDDO
    !
    ! ==== K_MT — fullchem_SulfurChemFuncs.F90:220-303, verbatim modulo the
    !      data-source reroute: State_Chm%WetAeroArea/AeroRadi ->
    !      State_Het%xArea/xRadi, filled from the Julia-exported timeline
    !      columns (the same surfaces the Julia GeosKMT reads,
    !      common.jl:204) — a role stand-in, NOT a copy
    !      fullChem_SetStateHet performs: :188 fills xArea with the DRY
    !      AeroArea, the WetAeroArea copy at :191 lands in H%wetArea,
    !      only the xRadi half (:189) is the same member.  Gates read the
    !      live, just-pinned C.
    !      Rows 1-3: fine sea salt (SALAAL, bin 11), SulfurChemFuncs:200-251
    !      K_MT(1): SALAAL + SO2 + O3 (SO2 limiting; /C(ind_O3) fold)
    !      K_MT(2): SALAAL + HCl     (HCl limiting)
    !      K_MT(3): SALAAL + HNO3    (HNO3 limiting)
    !      Rows 4-6: coarse sea salt (SALCAL, bin 12), same gamma ladder
    !      0.11/0.07/0.5 over SO2/HCl/HNO3, K_MT(4) adds the O3 gate +
    !      /C(ind_O3) fold — SulfurChemFuncs:253-303
    ! ======================================================================
    K_MT = 0.0_dp
    IF ( C(ind_SALAAL) > 0.1_dp ) THEN
      IF ( C(ind_O3) > 1.0e10_dp ) K_MT(1) = kIIR1Ltd( C(ind_SO2), C(ind_SALAAL), &
           Ars_L1k( State_Het%xArea(11), State_Het%xRadi(11), 0.11_dp, SR_MW(ind_SO2) ) ) / C(ind_O3)
      K_MT(2) = kIIR1Ltd( C(ind_HCl), C(ind_SALAAL), &
           Ars_L1k( State_Het%xArea(11), State_Het%xRadi(11), 0.07_dp, SR_MW(ind_HCl) ) )
      K_MT(3) = kIIR1Ltd( C(ind_HNO3), C(ind_SALAAL), &
           Ars_L1k( State_Het%xArea(11), State_Het%xRadi(11), 0.5_dp, SR_MW(ind_HNO3) ) )
    END IF
    IF ( C(ind_SALCAL) > 0.1_dp ) THEN
      IF ( C(ind_O3) > 1.0e10_dp ) K_MT(4) = kIIR1Ltd( C(ind_SO2), C(ind_SALCAL), &
           Ars_L1k( State_Het%xArea(12), State_Het%xRadi(12), 0.11_dp, SR_MW(ind_SO2) ) ) / C(ind_O3)
      K_MT(5) = kIIR1Ltd( C(ind_HCl), C(ind_SALCAL), &
           Ars_L1k( State_Het%xArea(12), State_Het%xRadi(12), 0.07_dp, SR_MW(ind_HCl) ) )
      K_MT(6) = kIIR1Ltd( C(ind_HNO3), C(ind_SALCAL), &
           Ars_L1k( State_Het%xArea(12), State_Het%xRadi(12), 0.5_dp, SR_MW(ind_HNO3) ) )
    END IF
    ! ==== end K_MT =========================================================
    !
    ! ---- (4) K_CLD(1:6) / K_MDL — Julia-exported fallback columns (the
    !          fills live inside the unbuildable SET_SO2 / Cloud_CH2O_MDL
    !          closure; the timeline columns are GeosHetRates.geos_het_k at
    !          scenario(t) x the live solution state, pure CGS — exactly
    !          what the Fortran module arrays consume)
    DO j = 1, 6
       K_CLD(j) = tl(T_K_CLD + j - 1)
    ENDDO
    K_MDL = tl(T_K_MDL)
    !
    ! ---- (5) loud guard: a non-finite K would poison the whole tick ------
    DO j = 1, 6
       IF (K_MT(j) /= K_MT(j) .OR. ABS(K_MT(j)) > HUGE(1.0_dp) .OR. &
            K_CLD(j) /= K_CLD(j) .OR. ABS(K_CLD(j)) > HUGE(1.0_dp)) THEN
          PRINT *, 'ERROR: non-finite K_MT/K_CLD(', j, ') at t = ', t
          STOP 1
       ENDIF
    ENDDO
    IF (K_MDL /= K_MDL .OR. ABS(K_MDL) > HUGE(1.0_dp)) THEN
       PRINT *, 'ERROR: non-finite K_MDL at t = ', t; STOP 1
    ENDIF
  END SUBROUTINE het_tick_fill

  SUBROUTINE check_het_final_state()
    ! Final-tick het-mode validation (the het twin of gas mode's t=0
    ! check_het_inert): after the last Integrate every species must be
    ! finite — a NaN/Inf anywhere in C means a K array or State_Het fill
    ! misbehaved somewhere along the run (v /= v is NaN, |v| > HUGE is Inf).
    INTEGER :: j
    DO j = 1, NSPEC
       IF (C(j) /= C(j) .OR. ABS(C(j)) > HUGE(1.0_dp)) THEN
          PRINT *, 'ERROR: species ', TRIM(SPC_NAMES(j)), &
                   ' is NaN/Inf at the final tick (het fill misbehaved)'
          STOP 1
       ENDIF
    ENDDO
    WRITE(*,'(A,I0,A)') '  het final-tick check: all ', NSPEC, &
         ' species finite (K arrays / State_Het behaved)'
  END SUBROUTINE check_het_final_state

  SUBROUTINE fill_met_globals(temp_in, numden_in, h2o_in, relhum_in, suncos_in)
    ! Fill the met globals the generated Update_RCONST and the het rate
    ! functions read, from one (T, NUMDEN, H2O, RELHUM, SUNCOS) tuple.
    ! Gas mode: the constant box of the frozen reference run (pinned
    ! constants at the top, RELHUM/SUNCOS inert).  Het mode: called per
    ! tick with the timeline row's values.
    REAL(dp), INTENT(IN) :: temp_in, numden_in, h2o_in, relhum_in, suncos_in
    TEMP            = temp_in
    INV_TEMP        = 1.0_dp / TEMP
    SR_TEMP         = SQRT(TEMP)
    TEMP_OVER_K300  = TEMP / 300.0_dp
    K300_OVER_TEMP  = 300.0_dp / TEMP
    FOUR_R_T        = 4.0_dp * CON_R * TEMP
    FOUR_RGASLATM_T = 4.0_dp * RGASLATM_L * TEMP
    EIGHT_RSTARG_T  = 8.0_dp * RSTARG_L * TEMP
    NUMDEN          = numden_in
    H2O             = h2o_in
    RELHUM          = relhum_in
    SUNCOS          = suncos_in
  END SUBROUTINE fill_met_globals

  SUBROUTINE check_het_inert()
    ! t=0 only, AFTER Update_RCONST and BEFORE the het zeroing: with the
    ! zeroed State_Het every heterogeneous RCONST row must already compute
    ! to EXACTLY zero.  RCONST is state-independent under the constant gas
    ! met, so the integrator's internal Update_RCONST calls (ICNTRL(15)
    ! default 5) then reproduce the same zeros and the tick-level zeroing
    ! is preserved in effect.  A NaN also trips this (NaN /= 0 is true).
    ! If this ever fires, the integrator must stop updating internally
    ! (ICNTRL(15) = -1, the Phase-0 kpp_standalone_init default) so the
    ! tick-level zeros survive — see README.
    INTEGER :: j
    DO j = 1, nhet
       IF (RCONST(het_idx(j)) /= 0.0_dp) THEN
          PRINT *, 'ERROR: het RCONST(', het_idx(j), ') = ', &
                   RCONST(het_idx(j)), ' is nonzero at zero State_Het ', &
                   '(gas-mode inertness broken)'
          STOP 1
       ENDIF
    ENDDO
    WRITE(*,'(A,I0,A)') '  het inertness check: all ', nhet, &
         ' het rows compute to exact 0 at zero State_Het'
  END SUBROUTINE check_het_inert

  SUBROUTINE write_state_row(nsec)
    ! One CSV row: '<nsec>.0,<C(1)>,...,<C(NSPEC)>' (%.6e values).  The time
    ! column format matches the frozen Julia reference bitwise (0.0, 600.0,
    ! ..., 345600.0 — the build script diffs the two columns as strings).
    INTEGER, INTENT(IN) :: nsec
    INTEGER :: j
    WRITE(LU_OUT,'(I0,".0")',ADVANCE='no') nsec
    DO j = 1, NSPEC
       WRITE(LU_OUT,'(A,ES13.6)',ADVANCE='no') ',', C(j)
    ENDDO
    WRITE(LU_OUT,'(A)') ''
  END SUBROUTINE write_state_row

END PROGRAM kpp_box_driver
