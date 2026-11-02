!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! KPP reference box (Phase-2 Task 5) — t=0 rate-parity check program.
!
! Pure read-compute-write helper (NOT a box integration — no ODE solve,
! no srun): proves the REAL Fortran het chain wired in Task 4, driven on
! the scenario timeline's explicit t=0 row + the het IC, reproduces the
! Julia-exported timeline rates at t=0.  Replicates the driver's het tick
! EXACTLY, minus the slot-J/PHOTOL/Update_RCONST/Integrate steps (the
! chain fills the K arrays; nothing integrates):
!
!   species_table -> MW  (fullchem_ConvertAlkToEquiv reads
!                         MW(ind_SALAAL)/MW(ind_SALCAL), gckpp globals)
!   host_state_init -> fullchem_InitSulfurChem -> 14 SetStateHet db ids
!   Initialize() -> het IC (ic_het_kpp.csv, molec/cm3)
!   State_Het fixed members (TurnOffHetRates/AVO/PI, driver section 3)
!   fill_met_globals <- timeline t=0 (temp/numden/h2o/relhum/suncos)
!   pin-6 -> host_fill_tick -> fullchem_ConvertAlkToEquiv ->
!   fullchem_SulfurAqChem [K_MT] -> fullchem_SulfurCldChem/SET_SO2
!   [K_CLD/K_MDL] -> fupdateHOBr/HOCl=1 -> fullChem_SetStateHet
!   [State_Het: KaqHMS/KaqHMS2]
!
! Archive (one CSV row, %.16e): K_MT(1..6), K_CLD(1..6), K_MDL,
! KaqHMS, KaqHMS2, KHETI_SLA_1 — the gckpp module arrays (commonIncludeVars
! .H #INLINE'd into gckpp_Global; USE gckpp_Global exposes them), the two
! HetState members fullChem_SetStateHet fills (SulfurChemFuncs AEROSOL
! channel analog at HetStateFuncs :724/:731), and State_Chm%KHETI_SLA
! (1,1,1,1) read back after the chain (the glue fills it from the
! timeline; SetStateHet only COPIES it into State_Het at :811).
!
! stdout contract (pytest): per-row "T0 K_CLD(i) rel" observational lines
! + the "T0 K_MDL ratio" line (Julia computes a pure closed form vs the
! Fortran's in-gate coupling — documented deviation, ratio printed with NO
! threshold) + the qualitative archives.  The HARD gates live in
! tests/test_host_t0_parity.py (controller ruling 2026-11-03): K_CLD(6)
! rel <= 1e-12 and the KHETI_SLA_1 round-trip rel <= 1e-12 — the two
! quantities identical by construction.  K_CLD(1..5) carry NO threshold:
! the timeline k_cld_* columns are Julia PRESCRIBED-SCENARIO values
! (LWC=3.0e-7, H+=1e-4, MnII=1e-6, FeIII=5e-6) while this chain derives
! its cloud inputs from box state (LWC=2.3698e-8, H+=1e-3 via GET_HPLUS,
! metals=0 dust-free) — bitwise parity unreachable by design; rel errors
! + the input-gap decomposition are archived/printed as the finding.
!
! Timeline re-read is the DRIVER's approach (build_timeline_index): every
! one of the 147 columns resolved BY NAME against the byte-gated header
! literal, canonical tlcan(:) handed to the glue — header permutation
! tolerated, unknown/duplicate/missing column aborts loudly.
!
! Usage:
!   ./t0_rate_check.exe <species_database.yml> <timeline.csv>
!                       <ic_het_kpp.csv> <educt_pin_kpp.csv>
!                       <species_table.csv> <out_csv>
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

PROGRAM t0_rate_check

  USE GcKpp_Precision,  ONLY: dp
  USE GcKpp_Parameters, ONLY: NSPEC
  USE GcKpp_Monitor,    ONLY: SPC_NAMES
  USE gckpp_Global,     ONLY: C, MW, SR_MW, State_Het, K_MT, K_CLD,       &
                               K_MDL, TEMP, INV_TEMP, SR_TEMP,            &
                               TEMP_OVER_K300, K300_OVER_TEMP, CON_R,     &
                               FOUR_R_T, FOUR_RGASLATM_T,                 &
                               EIGHT_RSTARG_T, NUMDEN, H2O, RELHUM,       &
                               SUNCOS
  USE gckpp_Initialize, ONLY: Initialize
  ! The glue module owns the host state objects (constructed once in
  ! host_state_init, filled by host_fill_tick); the two chain files are
  ! the real mechanism-side entry points (staged beside the executable by
  ! build_phase1.sh assemble_gas since Task 4).
  USE kpp_box_host_glue, ONLY: host_state_init, host_fill_tick,          &
                               Input_Opt, State_Chm, State_Met,          &
                               State_Grid, State_Diag
  USE fullchem_SulfurChemFuncs, ONLY: fullchem_InitSulfurChem,            &
                               fullchem_ConvertAlkToEquiv,                &
                               fullchem_SulfurAqChem,                     &
                               fullchem_SulfurCldChem
  USE fullchem_HetStateFuncs, ONLY: fullChem_SetStateHet
  USE State_Chm_Mod, ONLY: Ind_     ! species-database ModelId lookup
  USE ErrCode_Mod,   ONLY: GC_SUCCESS

  IMPLICIT NONE

  !~~~ File units
  INTEGER, PARAMETER :: LU_SPEC = 10   ! species_table.csv
  INTEGER, PARAMETER :: LU_IC   = 11   ! ic_het_kpp.csv
  INTEGER, PARAMETER :: LU_TL   = 14   ! scenario/timeline.csv (t=0 row)
  INTEGER, PARAMETER :: LU_EDU  = 15   ! educt_pin_kpp.csv
  INTEGER, PARAMETER :: LU_OUT  = 20   ! host_t0_rates.csv

  !~~~ GEOS-Chem physical constants for the derived-temperature globals
  !    (physconsts.F90 values; the driver's pinned literals — FOUR_R_T/
  !    FOUR_RGASLATM_T/EIGHT_RSTARG_T are read by the chain's gamma
  !    functions, e.g. SetStateHet's CH2O block HetStateFuncs :693).
  REAL(dp), PARAMETER :: RGASLATM_L = 8.2057e-2_dp  ! L atm / (mol K)
  REAL(dp), PARAMETER :: RSTARG_L   = 8.3145e0_dp   ! J / (mol K)

  !~~~ Byte contract with the Task-3 export: == EXPECTED_TIMELINE_HEADER
  !    in kpp_box_driver.F90 (== KPP_TIMELINE_HEADER in
  !    julia_runner/drivers/het_box.jl; tests/test_kpp_phase1_export.py
  !    byte-compares the driver's copy).  Copied verbatim from the driver
  !    (single physical line; compile with -ffree-line-length-none).
  CHARACTER(LEN=*), PARAMETER :: EXPECTED_TIMELINE_HEADER='t_s,suncos,relhum,temp,numden,h2o,natSurface,stratBox,aClArea,aClRadi,aClVol,aIce,aLiq,aWater_1,aWater_2,Br_conc_Cld,Br_conc_SSA,Br_conc_SSC,Br_over_Cl_Cld,Br_over_Cl_SSA,Br_over_Cl_SSC,Cl_conc_Cld,Cl_conc_SSA,Cl_conc_SSC,cldFr,clearFr,frac_Br_CldA,frac_Br_CldC,frac_Br_CldG,frac_Cl_CldA,frac_Cl_CldC,frac_Cl_CldG,frac_HSO3_aq,frac_SALACL,frac_SO3_aq,gamma_HO2,gamma_SO2_TMI,gamma_SO2_H2O2,gamma_SO2_O3,gamma_SO2_NO2,gamma_SO2_CH2O,KaqHMS,KaqHMS2,HBr_theta,HCl_theta,H_conc_LCl,H_conc_SSA,H_conc_SSC,HNO3_theta,HSO3_aq,SO3_aq,HSO3m,SO3mm,TSO3_aq,H_plus,KHETI_SLA_1,KHETI_SLA_2,KHETI_SLA_3,KHETI_SLA_4,KHETI_SLA_5,KHETI_SLA_6,KHETI_SLA_7,KHETI_SLA_8,KHETI_SLA_9,KHETI_SLA_10,KHETI_SLA_11,HSO4_molal,NO3_molal,SO4_molal,pHCloud,pHSSA_1,pHSSA_2,OMOC_POA,OMOC_OPOA,rIce,rLiq,f_Acid_SSA,f_Acid_SSC,f_Alk_SSA,f_Alk_SSC,SSA_is_Alk,SSA_is_Acid,SSC_is_Alk,SSC_is_Acid,xArea_1,xArea_2,xArea_3,xArea_4,xArea_5,xArea_6,xArea_7,xArea_8,xArea_9,xArea_10,xArea_11,xArea_12,xArea_13,xArea_14,xH2O_1,xH2O_2,xH2O_3,xH2O_4,xH2O_5,xH2O_6,xH2O_7,xH2O_8,xH2O_9,xH2O_10,xH2O_11,xH2O_12,xH2O_13,xH2O_14,xRadi_1,xRadi_2,xRadi_3,xRadi_4,xRadi_5,xRadi_6,xRadi_7,xRadi_8,xRadi_9,xRadi_10,xRadi_11,xRadi_12,xRadi_13,xRadi_14,xVol_1,xVol_2,xVol_3,xVol_4,xVol_5,xVol_6,xVol_7,xVol_8,xVol_9,xVol_10,xVol_11,xVol_12,xVol_13,xVol_14,k_cld_1,k_cld_2,k_cld_3,k_cld_4,k_cld_5,k_cld_6,k_mdl'

  !~~~ Timeline canonical slots — the driver's table verbatim
  !    (kpp_box_driver.F90 :193-229; the header itself is byte-gated, so
  !    the two tables cannot drift apart silently).
  INTEGER, PARAMETER :: NTL_COL = 147   ! timeline columns (byte contract)
  INTEGER, PARAMETER :: MAX_EDUCT = 16  ! educt_pin_kpp.csv capacity
  ! met + t
  INTEGER, PARAMETER :: T_T=1, T_SUNCOS=2, T_RELHUM=3, T_TEMP=4, &
                        T_NUMDEN=5, T_H2O=6
  ! (only the slots this program consumes are named below; the full 147
  !  canonical ORDER comes from EXPECTED_TIMELINE_HEADER itself)
  INTEGER, PARAMETER :: T_KHETI_SLA=56   ! KHETI_SLA(1:11) base
  INTEGER, PARAMETER :: T_KAQHMS=42, T_KAQHMS2=43
  INTEGER, PARAMETER :: T_K_CLD=141      ! k_cld_1..6       base
  INTEGER, PARAMETER :: T_K_MDL=147
  !
  CHARACTER(LEN=32) :: tl_canon(NTL_COL)  ! canonical names (EXPECTED order)
  CHARACTER(LEN=32) :: tl_name            ! one header token
  INTEGER :: tl_col(NTL_COL) = 0          ! canonical slot -> header column
  INTEGER :: ncol_tl = 0
  REAL(dp) :: rowbuf(NTL_COL)             ! one timeline row, header order
  REAL(dp) :: tlcan(NTL_COL)              ! the same row, canonical order
  !
  ! Educt pin table — the driver's 6b classification verbatim: the 6
  ! AEROSOL educts are PINNED (pre-fill), the 3 GAS educts are RELEASED
  ! to the evolving state (here: the IC value stands).
  INTEGER  :: n_educt = 0
  INTEGER  :: educt_idx(MAX_EDUCT)
  REAL(dp) :: educt_val(MAX_EDUCT)
  INTEGER, PARAMETER :: N_PIN_AER = 6, N_PIN_REL = 3
  CHARACTER(LEN=8), PARAMETER :: PIN_AER_NAME(N_PIN_AER) =                &
       (/ 'SALAAL ', 'SALCAL ', 'SALACL ', 'SALCCL ', 'BrSALA ',          &
          'BrSALC ' /)
  CHARACTER(LEN=8), PARAMETER :: PIN_REL_NAME(N_PIN_REL) =                &
       (/ 'HCl    ', 'HBr    ', 'H2O    ' /)
  INTEGER  :: n_released = 0
  !
  ! The 14 SetStateHet id_* DATABASE ModelIds (call order: DSTbin1-7,
  ! pFe, SALA, SALAAL, SALC, SALCAL, SO2, SO4) — classic
  ! fullchem_mod.F90:3596-:3614 parity.
  INTEGER  :: ssh_id(14)
  CHARACTER(LEN=8), PARAMETER :: ssh_name(14) =                           &
       (/ 'DSTbin1', 'DSTbin2', 'DSTbin3', 'DSTbin4', 'DSTbin5',          &
          'DSTbin6', 'DSTbin7', 'pFe    ', 'SALA   ', 'SALAAL ',          &
          'SALC   ', 'SALCAL ', 'SO2    ', 'SO4    ' /)
  !
  CHARACTER(LEN=512) :: db_path, tl_path, ic_path, ed_path, st_path, out_csv
  ! (line: long enough for the 1.35 kB timeline header)
  CHARACTER(LEN=2048) :: line
  CHARACTER(LEN=64)  :: nm, ic_name
  INTEGER  :: nargs, ios, i, k, idx
  REAL(dp) :: val, mw_val, trow
  INTEGER  :: chain_rc
  LOGICAL  :: size_res_ignored
  LOGICAL  :: exist

  !------------------------------------------------------------------------
  ! 0. Arguments
  !------------------------------------------------------------------------
  nargs = COMMAND_ARGUMENT_COUNT()
  IF (nargs /= 6) THEN
     PRINT *, 'usage: t0_rate_check.exe <species_database.yml> ' //      &
              '<timeline.csv> <ic_het_kpp.csv> <educt_pin_kpp.csv> ' //  &
              '<species_table.csv> <out_csv>'
     STOP 1
  ENDIF
  CALL GET_COMMAND_ARGUMENT(1, db_path)
  CALL GET_COMMAND_ARGUMENT(2, tl_path)
  CALL GET_COMMAND_ARGUMENT(3, ic_path)
  CALL GET_COMMAND_ARGUMENT(4, ed_path)
  CALL GET_COMMAND_ARGUMENT(5, st_path)
  CALL GET_COMMAND_ARGUMENT(6, out_csv)
  WRITE(*,'(A)') 't0_rate_check: timeline=' // TRIM(tl_path)

  !------------------------------------------------------------------------
  ! 1. Species table -> MW + SR_MW (ConvertAlkToEquiv reads
  !    MW(ind_SALAAL)/MW(ind_SALCAL); fullchem_SulfurAqChem's K_MT path
  !    passes srMw = SR_MW(ind_SO2/HCl/HNO3) into Ars_L1k — an unfilled
  !    SR_MW makes dfkg=Inf -> kISource=Inf -> Is_SafeDiv traps -> every
  !    K_MT collapses to exactly 0; SR_MW = SQRT(MW) like the driver)
  !------------------------------------------------------------------------
  INQUIRE(FILE=TRIM(st_path), EXIST=exist)
  IF (.NOT. exist) THEN
     PRINT *, 'ERROR: species table missing: ', TRIM(st_path)
     STOP 1
  ENDIF
  OPEN(LU_SPEC, FILE=TRIM(st_path), STATUS='old', ACTION='read', IOSTAT=ios)
  IF (ios /= 0) THEN
     PRINT *, 'ERROR: cannot open ', TRIM(st_path); STOP 1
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
  WRITE(*,'(A,I0,A)') '  species table: ', NSPEC, ' rows -> MW + SR_MW filled'

  !------------------------------------------------------------------------
  ! 2. Host chain init (the driver's 1b sequence verbatim)
  !------------------------------------------------------------------------
  INQUIRE(FILE=TRIM(db_path), EXIST=exist)
  IF (.NOT. exist) THEN
     PRINT *, 'ERROR: species database missing: ', TRIM(db_path)
     STOP 1
  ENDIF
  CALL host_state_init(TRIM(db_path))

  ! Resolve SET_SO2's module ids once (fullchem_InitSulfurChem): the
  ! "IF (id_H2O2 < 0 .or. id_SO2 < 0) RETURN" guard does NOT trip on the
  ! 0 default, so skipping this would read Spc(0) out of bounds.
  CALL fullchem_InitSulfurChem(chain_rc)
  IF (chain_rc /= GC_SUCCESS) THEN
     PRINT *, 'ERROR: fullchem_InitSulfurChem failed, RC=', chain_rc
     STOP 1
  ENDIF

  ! The 14 fullChem_SetStateHet id_* arguments are DATABASE ModelIds.
  DO i = 1, 14
     ssh_id(i) = Ind_( TRIM(ssh_name(i)) )
     IF (ssh_id(i) <= 0) THEN
        PRINT *, 'ERROR: SetStateHet id species missing from the ',   &
                 'species database: ', TRIM(ssh_name(i))
        STOP 1
     ENDIF
  ENDDO
  WRITE(*,'(A,I0,A)') '  host chain init: ', 14,                        &
       ' SetStateHet db ids resolved; InitSulfurChem done'

  !------------------------------------------------------------------------
  ! 3. Fixed State_Het members (the driver sets them once at init; the
  !    chain reads H%AVO/H%PI, e.g. HetStateFuncs :759 H%speed)
  !------------------------------------------------------------------------
  State_Het%TurnOffHetRates = .false.   ! plan contract
  State_Het%AVO = 6.022140857e23_dp
  State_Het%PI  = 3.14159265358979d0

  !------------------------------------------------------------------------
  ! 4. Initialize() + het IC (the driver's section 4 verbatim: Initialize
  !    sets the constant rate coefficients KPP factors out of
  !    Update_RCONST and zeroes C — call BEFORE loading the IC)
  !------------------------------------------------------------------------
  CALL Initialize()
  INQUIRE(FILE=TRIM(ic_path), EXIST=exist)
  IF (.NOT. exist) THEN
     PRINT *, 'ERROR: IC file missing: ', TRIM(ic_path); STOP 1
  ENDIF
  OPEN(LU_IC, FILE=TRIM(ic_path), STATUS='old', ACTION='read', IOSTAT=ios)
  IF (ios /= 0) THEN
     PRINT *, 'ERROR: cannot open ', TRIM(ic_path); STOP 1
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

  !------------------------------------------------------------------------
  ! 5. Timeline: header name-index (the driver's build_timeline_index)
  !    + the FIRST data row (the explicit t=0 row)
  !------------------------------------------------------------------------
  INQUIRE(FILE=TRIM(tl_path), EXIST=exist)
  IF (.NOT. exist) THEN
     PRINT *, 'ERROR: timeline missing: ', TRIM(tl_path); STOP 1
  ENDIF
  OPEN(LU_TL, FILE=TRIM(tl_path), STATUS='old', ACTION='read', IOSTAT=ios)
  IF (ios /= 0) THEN
     PRINT *, 'ERROR: cannot open ', TRIM(tl_path); STOP 1
  ENDIF
  READ(LU_TL,'(A)') line
  IF (TRIM(line) /= EXPECTED_TIMELINE_HEADER) THEN
     PRINT *, 'ERROR: timeline header does not match ' //               &
              'EXPECTED_TIMELINE_HEADER (drift between the Task-3 ' //  &
              'export and this program)'
     STOP 1
  ENDIF
  CALL build_timeline_index(line)
  READ(LU_TL,*,IOSTAT=ios) rowbuf(1:ncol_tl)
  IF (ios /= 0) THEN
     PRINT *, 'ERROR: timeline.csv: t=0 data-row read failed'; STOP 1
  ENDIF
  trow = rowbuf(tl_col(T_T))
  IF (trow /= 0.0_dp) THEN
     PRINT *, 'ERROR: timeline first data row is not the t=0 row: t = ', trow
     STOP 1
  ENDIF
  CLOSE(LU_TL)
  WRITE(*,'(A,I0,A)') '  timeline t=0 row loaded (', NTL_COL,            &
       ' columns name-indexed)'

  !------------------------------------------------------------------------
  ! 6. Educt pin table (the driver's 6b classification verbatim)
  !------------------------------------------------------------------------
  INQUIRE(FILE=TRIM(ed_path), EXIST=exist)
  IF (.NOT. exist) THEN
     PRINT *, 'ERROR: educt pin table missing: ', TRIM(ed_path); STOP 1
  ENDIF
  OPEN(LU_EDU, FILE=TRIM(ed_path), STATUS='old', ACTION='read', IOSTAT=ios)
  IF (ios /= 0) THEN
     PRINT *, 'ERROR: cannot open ', TRIM(ed_path); STOP 1
  ENDIF
  READ(LU_EDU,'(A)') line  ! header: kpp_index,kpp_name,value
  DO
     READ(LU_EDU,*,IOSTAT=ios) idx, nm, val
     IF (ios /= 0) EXIT   ! EOF ends the table
     IF (idx < 1 .OR. idx > NSPEC) THEN
        PRINT *, 'ERROR: educt_pin_kpp.csv index ', idx,                 &
                 ' outside 1..NSPEC=', NSPEC; STOP 1
     ENDIF
     IF (TRIM(nm) /= TRIM(SPC_NAMES(idx))) THEN
        PRINT *, 'ERROR: educt_pin_kpp.csv name drift at index ', idx,   &
                 ': ', TRIM(nm), ' vs gckpp_Monitor ',                   &
                 TRIM(SPC_NAMES(idx))
        STOP 1
     ENDIF
     IF (ANY(PIN_AER_NAME == TRIM(nm))) THEN
        IF (ANY(educt_idx(1:n_educt) == idx)) THEN
           PRINT *, 'ERROR: educt_pin_kpp.csv duplicate row for ',       &
                    TRIM(nm)
           STOP 1
        ENDIF
        n_educt = n_educt + 1
        IF (n_educt > MAX_EDUCT) THEN
           PRINT *, 'ERROR: educt_pin_kpp.csv exceeds MAX_EDUCT=',       &
                    MAX_EDUCT
           STOP 1
        ENDIF
        educt_idx(n_educt) = idx
        educt_val(n_educt) = val
     ELSE IF (ANY(PIN_REL_NAME == TRIM(nm))) THEN
        n_released = n_released + 1
     ELSE
        PRINT *, 'ERROR: educt_pin_kpp.csv row not in the 6-pin or ',    &
                 '3-release tables: ', TRIM(nm)
        STOP 1
     ENDIF
  ENDDO
  CLOSE(LU_EDU)
  IF (n_educt /= N_PIN_AER .OR. n_released /= N_PIN_REL) THEN
     PRINT *, 'ERROR: educt_pin_kpp.csv classified ', n_educt,           &
              ' pinned + ', n_released, ' released rows, want ',         &
              N_PIN_AER, ' + ', N_PIN_REL
     STOP 1
  ENDIF
  WRITE(*,'(A,I0,A)') '  educt pin table: ', n_educt,                    &
       ' aerosol educts pinned (pre-fill); HCl/HBr/H2O released'

  !------------------------------------------------------------------------
  ! 7. THE TICK (the driver's het_tick_fill at t=0, verbatim order):
  !    met globals -> pin-6 -> canonicalize + host_fill_tick -> chain
  !------------------------------------------------------------------------
  ! ---- (1) met globals (the timeline temp drives every derived form;
  !          fullchem_mod's REMARKS :911-:916 put the gridbox values
  !          BEFORE the sulfur rates that read them)
  CALL fill_met_globals(tl(T_TEMP), tl(T_NUMDEN), tl(T_H2O),             &
                        tl(T_RELHUM), tl(T_SUNCOS))
  !
  ! ---- (2) pin the 6 aerosol educts BEFORE host_fill_tick (amended
  !          controller ruling: the chain's gates read Species%Conc and
  !          the fill's identity mapping carries C into Species)
  DO k = 1, n_educt
     C(educt_idx(k)) = educt_val(k)
  ENDDO
  !
  ! ---- (3) host state (glue): timeline row in CANONICAL slot order +
  !          Species%Conc identity from the just-pinned C
  DO i = 1, NTL_COL
     tlcan(i) = rowbuf(tl_col(i))
  ENDDO
  CALL host_fill_tick(tlcan, C)
  !
  ! ---- (4) the real chain (rates-before-SetStateHet, fullchem_mod.F90
  !          REMARKS :2800-:2805).  ConvertAlkToEquiv scales C(ind_SALAAL)/
  !          C(ind_SALCAL) to equivalents IN THE C VECTOR ONLY.
  CALL fullchem_ConvertAlkToEquiv()

  CALL fullchem_SulfurAqChem( I=1,          J=1,          L=1,           &
       Input_Opt=Input_Opt, State_Chm=State_Chm,                         &
       State_Grid=State_Grid, State_Met=State_Met, RC=chain_rc )
  IF (chain_rc /= GC_SUCCESS) THEN
     PRINT *, 'ERROR: fullchem_SulfurAqChem failed, RC=', chain_rc
     STOP 1
  ENDIF

  ! SulfurCldChem -> SET_SO2 fills K_CLD(1:6)/K_MDL.  size_res comes back
  ! OUT and is IGNORED (its TRUE branch would call fullchem_HetDropChem,
  ! a path the box never takes).
  CALL fullchem_SulfurCldChem( I=1,         J=1,         L=1,            &
       Input_Opt=Input_Opt, State_Chm=State_Chm,                         &
       State_Diag=State_Diag, State_Grid=State_Grid,                     &
       State_Met=State_Met, size_res=size_res_ignored, RC=chain_rc )
  IF (chain_rc /= GC_SUCCESS) THEN
     PRINT *, 'ERROR: fullchem_SulfurCldChem (SET_SO2) failed, RC=',     &
              chain_rc
     STOP 1
  ENDIF

  ! fupdateHOBr/HOCl = 1 right after the cloud sulfur chem (classic
  ! fullchem_mod.F90 :966-:967) so SetStateHet's HBr/HCl theta folds see
  ! the fresh-update flag.
  State_Chm%fupdateHOBr(1,1,1) = 1.0
  State_Chm%fupdateHOCl(1,1,1) = 1.0

  ! SetStateHet owns State_Het (fills KaqHMS/KaqHMS2 in its AEROSOL
  ! channel, HetStateFuncs :724/:731).
  CALL fullChem_SetStateHet( I=1,          J=1,          L=1,            &
       id_DSTbin1=ssh_id(1),  id_DSTbin2=ssh_id(2),                      &
       id_DSTbin3=ssh_id(3),  id_DSTbin4=ssh_id(4),                      &
       id_DSTbin5=ssh_id(5),  id_DSTbin6=ssh_id(6),                      &
       id_DSTbin7=ssh_id(7),  id_pFe=ssh_id(8),                          &
       id_SALA=ssh_id(9),     id_SALAAL=ssh_id(10),                      &
       id_SALC=ssh_id(11),    id_SALCAL=ssh_id(12),                      &
       id_SO2=ssh_id(13),     id_SO4=ssh_id(14),                         &
       Input_Opt=Input_Opt, State_Chm=State_Chm,                         &
       State_Met=State_Met, H=State_Het, RC=chain_rc )
  IF (chain_rc /= GC_SUCCESS) THEN
     PRINT *, 'ERROR: fullChem_SetStateHet failed, RC=', chain_rc
     STOP 1
  ENDIF

  !------------------------------------------------------------------------
  ! 8. Loud non-finite guard (the driver's het_tick_fill step 5 verbatim,
  !    plus the archived extras)
  !------------------------------------------------------------------------
  DO i = 1, 6
     IF (K_MT(i) /= K_MT(i) .OR. ABS(K_MT(i)) > HUGE(1.0_dp) .OR.        &
          K_CLD(i) /= K_CLD(i) .OR. ABS(K_CLD(i)) > HUGE(1.0_dp)) THEN
        PRINT *, 'ERROR: non-finite K_MT/K_CLD(', i, ') at t=0'
        STOP 1
     ENDIF
  ENDDO
  IF (K_MDL /= K_MDL .OR. ABS(K_MDL) > HUGE(1.0_dp)) THEN
     PRINT *, 'ERROR: non-finite K_MDL at t=0'; STOP 1
  ENDIF
  IF (State_Het%KaqHMS  /= State_Het%KaqHMS  .OR.                        &
       ABS(State_Het%KaqHMS)  > HUGE(1.0_dp) .OR.                        &
       State_Het%KaqHMS2 /= State_Het%KaqHMS2 .OR.                        &
       ABS(State_Het%KaqHMS2) > HUGE(1.0_dp)) THEN
     PRINT *, 'ERROR: non-finite KaqHMS/KaqHMS2 at t=0'; STOP 1
  ENDIF

  !------------------------------------------------------------------------
  ! 9. Observational stdout: K_CLD rel vs the timeline's Julia columns,
  !    the K_MDL ratio (NO threshold — documented Julia deviation), the
  !    qualitative archives.  pH/LWC diagnostics for interpretation.
  !------------------------------------------------------------------------
  DO i = 1, 6
     WRITE(*,'(A,I0,A,ES24.16,A,ES24.16,A,ES11.3)')                      &
          'T0 K_CLD(', i, ') fortran=', K_CLD(i),                        &
          '  julia=', tl(T_K_CLD+i-1), '  rel=',                         &
          ABS(K_CLD(i)-tl(T_K_CLD+i-1))/ABS(tl(T_K_CLD+i-1))
  ENDDO
  WRITE(*,'(A,ES11.3)')    'T0 K_MDL ratio = ', K_MDL/tl(T_K_MDL)
  WRITE(*,'(A,ES24.16,A,ES24.16)')                                        &
       'T0 K_MDL     fortran=', K_MDL, '  julia=', tl(T_K_MDL)
  WRITE(*,'(A,ES24.16,A,ES24.16)')                                        &
       'T0 KaqHMS/KaqHMS2 fortran=', State_Het%KaqHMS,                   &
       '  /', State_Het%KaqHMS2
  WRITE(*,'(A,ES24.16,A,ES24.16)')                                        &
       'T0 KHETI_SLA_1 fortran=', State_Chm%KHETI_SLA(1,1,1,1),          &
       '  timeline=', tl(T_KHETI_SLA)
  WRITE(*,'(A,ES13.6,A,F8.3,A,ES13.6,A,ES13.6)')                          &
       'T0 chain state: pHCloud=', State_Chm%pHCloud(1,1,1),             &
       '  HPlusCloud=', State_Chm%HPlusCloud(1,1,1),                     &
       '  FeIII_A=', State_Chm%FeIII_A(1,1,1),                           &
       '  MnII_A=', State_Chm%MnII_A(1,1,1)
  WRITE(*,'(A,6ES15.6)') 'T0 K_MT archive:', K_MT(1:6)

  !------------------------------------------------------------------------
  ! 10. Archive CSV: one row of the chain-computed rates
  !------------------------------------------------------------------------
  OPEN(LU_OUT, FILE=TRIM(out_csv), STATUS='replace', ACTION='write',     &
       IOSTAT=ios)
  IF (ios /= 0) THEN
     PRINT *, 'ERROR: cannot open output ', TRIM(out_csv); STOP 1
  ENDIF
  WRITE(LU_OUT,'(A)') 'k_mt_1,k_mt_2,k_mt_3,k_mt_4,k_mt_5,k_mt_6,' //   &
       'k_cld_1,k_cld_2,k_cld_3,k_cld_4,k_cld_5,k_cld_6,' //             &
       'k_mdl,kaqhms,kaqhms2,kheti_sla_1'
  WRITE(LU_OUT,'(15(ES24.16,","),ES24.16)')                              &
       K_MT(1:6), K_CLD(1:6), K_MDL, State_Het%KaqHMS,                   &
       State_Het%KaqHMS2, State_Chm%KHETI_SLA(1,1,1,1)
  CLOSE(LU_OUT)
  WRITE(*,'(A)') 'T0 RATE CHECK COMPLETE'

CONTAINS

  !~~~ Timeline helpers — the driver's versions verbatim (split_csv,
  !    build_timeline_index, tl, fill_met_globals).

  SUBROUTINE split_csv(str, names, n)
    ! Split a comma-delimited header line into trimmed tokens.
    CHARACTER(LEN=*), INTENT(IN)  :: str
    CHARACTER(LEN=*), INTENT(OUT) :: names(:)
    INTEGER, INTENT(OUT)          :: n
    INTEGER :: ia, ib   ! (renamed: don't shadow anything at host scope)
    n = 0
    ia = 1
    DO ib = 1, LEN_TRIM(str) + 1
       IF (ib > LEN_TRIM(str) .OR. str(ib:ib) == ',') THEN
          IF (ib > ia) THEN
             n = n + 1
             IF (n <= SIZE(names)) names(n) = ADJUSTL(str(ia:ib-1))
          ENDIF
          ia = ib + 1
       ENDIF
    ENDDO
  END SUBROUTINE split_csv

  SUBROUTINE build_timeline_index(header_line)
    ! Resolve every timeline column BY NAME at init (never by position):
    ! the canonical names come from EXPECTED_TIMELINE_HEADER itself
    ! (single source), the header's own tokens are matched against them
    ! one by one.  Hard-fail contract: unknown header column -> abort
    ! with the name; duplicate -> abort; any canonical slot left
    ! unconsumed -> abort.
    CHARACTER(LEN=*), INTENT(IN) :: header_line
    CHARACTER(LEN=32) :: hname(NTL_COL)
    INTEGER :: p, s, found, ncanon
    CALL split_csv(EXPECTED_TIMELINE_HEADER, tl_canon, ncanon)
    IF (ncanon /= NTL_COL) THEN
       PRINT *, 'ERROR: EXPECTED_TIMELINE_HEADER splits into ', ncanon,  &
                ' names, want ', NTL_COL; STOP 1
    ENDIF
    CALL split_csv(header_line, hname, ncol_tl)
    IF (ncol_tl /= NTL_COL) THEN
       PRINT *, 'ERROR: timeline header has ', ncol_tl, ' columns, want '&
                , NTL_COL; STOP 1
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
          PRINT *, 'ERROR: timeline column ', TRIM(hname(p)),            &
                   ' is not a known column (no met/State_Het/K mapping)'
          STOP 1
       ENDIF
       IF (tl_col(found) /= 0) THEN
          PRINT *, 'ERROR: timeline column ', TRIM(hname(p)),            &
                   ' appears more than once'; STOP 1
       ENDIF
       tl_col(found) = p
    ENDDO
    DO s = 1, NTL_COL
       IF (tl_col(s) == 0) THEN
          PRINT *, 'ERROR: expected timeline column ',                   &
                   TRIM(tl_canon(s)), ' is missing from the header'
          STOP 1
       ENDIF
    ENDDO
  END SUBROUTINE build_timeline_index

  REAL(dp) FUNCTION tl(slot)
    ! One canonical-slot timeline value from the current row buffer.
    INTEGER, INTENT(IN) :: slot
    tl = rowbuf(tl_col(slot))
  END FUNCTION tl

  SUBROUTINE fill_met_globals(temp_in, numden_in, h2o_in, relhum_in, suncos_in)
    ! Fill the met globals the het chain reads, from one (T, NUMDEN, H2O,
    ! RELHUM, SUNCOS) tuple — the driver's version verbatim (the timeline
    ! row's values; FOUR_RGASLATM_T/EIGHT_RSTARG_T are read by SetStateHet,
    ! e.g. HetStateFuncs :693/:759).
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

END PROGRAM t0_rate_check
