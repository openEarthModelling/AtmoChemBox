PROGRAM kpp_box_driver
  !
  ! KPP reference-box driver — Phase-1 Task 4 (gas mode; het mode: Task 5).
  !
  ! Self-compute KPP/Fortran box for the GEOS-Chem 14.8.0 fullchem mechanism
  ! (gckpp_1480/, KPP 3.5.0 generated: NSPEC=362, NREACT=1067), driven on the
  ! SAME 60 s refresh grid as the frozen Julia ChemMechSim reference run:
  !
  !   per 60 s tick : read the slot_j_60s.csv row for t -> PHOTOL(1:177);
  !                   CALL Update_RCONST(C); zero the heterogeneous RCONST
  !                   rows (gen/het_rconst.idx, flat form of the
  !                   census.json het_rconst list); Integrate(t, t+60).
  !   per 600 s     : write one CSV row of all NSPEC species.
  !
  ! Gas mode is a CONSTANT box (fixed T/P/NUMDEN/H2O, photolysis is the only
  ! time-varying input); the output is the 4-day state CSV (577 rows:
  ! t=0 initial state after IC load + every 600 s through 345600) that Task 6
  ! plots against the frozen Julia gas reference
  ! (julia_runner/output/data/geoschem_fullchem_tuvx_1480/box_states_diurnal.csv).
  !
  ! Usage:
  !   ./kpp_box_driver.exe <mode> <gen_dir> <out_csv> [t_end_s] [atol_mult]
  !
  !     mode       'gas' (this task) | 'het' (Task 5; rejected for now)
  !     gen_dir    kpp_reference_box/gen — species_table.csv, slot_j_60s.csv,
  !                ic_gas_kpp.csv, het_rconst.idx; gen/scenario/timeline.csv
  !                is VALIDATED against EXPECTED_TIMELINE_HEADER when present
  !                (gas mode does not consume it — the check guards the het
  !                path of Task 5)
  !     out_csv    output state CSV (t_s,<SPC_NAMES in KPP index order>,
  !                %.6e molec/cm3)
  !     t_end_s    horizon in seconds; default 345600 (4 days).  The ATOL
  !                sensitivity sub-run uses 21600 (6 h).
  !     atol_mult  multiplier on the pinned ATOL (default 1.0; the
  !                sensitivity sub-run passes 10.0)
  !
  ! All inputs are FLAT files (Fortran never parses JSON): het_rconst.idx is
  ! derived from gen/census.json by build_phase1.sh (line 1 = count, then one
  ! reaction index per line).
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
  USE gckpp_Model
  USE gckpp_Initialize, ONLY: Initialize

  IMPLICIT NONE

  !~~~ File units
  INTEGER, PARAMETER :: LU_SPEC = 10   ! species_table.csv
  INTEGER, PARAMETER :: LU_IC   = 11   ! ic_<mode>_kpp.csv
  INTEGER, PARAMETER :: LU_SLOT = 12   ! slot_j_60s.csv (stays open)
  INTEGER, PARAMETER :: LU_HET  = 13   ! het_rconst.idx
  INTEGER, PARAMETER :: LU_TL   = 14   ! scenario/timeline.csv (header check)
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
  !    RELHUM/SUNCOS: t=0 anchors of the reference scenario (het-only
  !    consumers — the RELHUM/SUNCOS-gated rows are all heterogeneous).
  REAL(dp), PARAMETER :: BOX_RELHUM = 60.0_dp
  REAL(dp), PARAMETER :: BOX_SUNCOS = 0.5_dp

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
     ! ---- het-mode seam (Task 5) ------------------------------------------
     ! Task 5 extends this driver: IC switches to ic_het_kpp.csv, the
     ! constant met fill below becomes per-tick timeline.csv rows (the
     ! EXPECTED_TIMELINE_HEADER check already guards that file), and the
     ! K-fallback columns feed the het rows instead of the zeroing.  The
     ! tick loop, table plumbing and output writer are shared as-is.
     PRINT *, 'ERROR: het mode is not implemented yet (planned: Task 5)'
     STOP 1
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
  WRITE(*,'(A,I0,A)') '  het rows: ', nhet, ' (zeroed after every Update_RCONST)'

  !------------------------------------------------------------------------
  ! 3. Scenario globals (gas mode: constant box)
  !------------------------------------------------------------------------
  CALL fill_met_globals()   ! mode-branched: gas = constants (Task 5: timeline)
  State_Het%TurnOffHetRates = .false.   ! plan contract (gas mode)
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
  ! 6. Timeline header validation (when the export artifact is present —
  !    guards the Task-5 het path; gas mode does not consume the timeline)
  !------------------------------------------------------------------------
  path = TRIM(gen_dir) // '/scenario/timeline.csv'
  INQUIRE(FILE=TRIM(path), EXIST=exist)
  IF (exist) THEN
     OPEN(LU_TL, FILE=TRIM(path), STATUS='old', ACTION='read', IOSTAT=ios)
     IF (ios /= 0) THEN
        PRINT *, 'ERROR: cannot open ', TRIM(path); STOP 1
     ENDIF
     READ(LU_TL,'(A)') line
     CLOSE(LU_TL)
     IF (TRIM(line) /= EXPECTED_TIMELINE_HEADER) THEN
        PRINT *, 'ERROR: scenario/timeline.csv header does not match '// &
                 'EXPECTED_TIMELINE_HEADER (drift between the Task-3 '// &
                 'export and this driver)'
        STOP 1
     ENDIF
     WRITE(*,'(A)') '  timeline.csv header validated (147 columns)'
  ELSE
     WRITE(*,'(A)') '  timeline.csv absent — header check skipped'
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
  ! 8. Tick loop: slot row -> PHOTOL -> Update_RCONST -> zero het -> Integrate
  !------------------------------------------------------------------------
  ICNTRL = 0        ! zero-defaulted (Phase-0 precedent; auto-reduce inert)
  RCNTRL = 0.0_dp   ! -> integrator defaults: Rodas3, internal Update_* on
  ntick  = t_end_s / DT_TICK_S
  DO k = 0, ntick - 1
     t = REAL(k * DT_TICK_S, dp)

     ! (het-mode seam: Task 5 refreshes met/State_Het from the timeline row
     !  for t here; gas mode is constant — nothing to refresh)

     READ(LU_SLOT,*,IOSTAT=ios) trow, PHOTOL(1:NSLOT)
     IF (ios /= 0) THEN
        PRINT *, 'ERROR: slot_j_60s.csv: read failed at t = ', t; STOP 1
     ENDIF
     IF (trow /= t) THEN
        PRINT *, 'ERROR: slot_j_60s.csv: row time ', trow, ' != tick ', t
        STOP 1
     ENDIF

     CALL Update_RCONST(C)
     IF (k == 0) CALL check_het_inert()
     DO i = 1, nhet
        RCONST(het_idx(i)) = 0.0_dp
     ENDDO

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
  CLOSE(LU_SLOT)
  CLOSE(LU_OUT)

  WRITE(*,'(A,I0,A,I0,A)') 'kpp_box_driver: done — ', &
       t_end_s / DT_OUT_S + 1, ' state rows over ', t_end_s, ' s'
  WRITE(*,'(A)') 'DRIVER COMPLETE'

CONTAINS

  SUBROUTINE fill_met_globals()
    ! Gas mode: the constant box of the frozen reference run (see the pinned
    ! constants at the top — every value carries its provenance there).
    ! Task 5's het mode replaces this with per-tick timeline-driven fills.
    TEMP            = BOX_TEMP
    INV_TEMP        = 1.0_dp / TEMP
    SR_TEMP         = SQRT(TEMP)
    TEMP_OVER_K300  = TEMP / 300.0_dp
    K300_OVER_TEMP  = 300.0_dp / TEMP
    FOUR_R_T        = 4.0_dp * CON_R * TEMP
    FOUR_RGASLATM_T = 4.0_dp * RGASLATM_L * TEMP
    EIGHT_RSTARG_T  = 8.0_dp * RSTARG_L * TEMP
    NUMDEN          = BOX_NUMDEN
    H2O             = BOX_H2O
    RELHUM          = BOX_RELHUM
    SUNCOS          = BOX_SUNCOS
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
