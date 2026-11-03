!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! KPP reference box — pinned-state per-row HET rate dump (the deplete
! residual diagnostic, 2026-11-03).
!
! Pure read-compute-write helper (NOT a box integration — no ODE solve,
! no srun): for a LIST of states, replicate the hetd driver's per-tick
! chain EXACTLY (met globals -> host_fill_tick -> ConvertAlkToEquiv ->
! SulfurAqChem -> SulfurCldChem -> fupdateHOBr/HOCl=1 -> SetStateHet ->
! Update_RCONST) and dump
!
!   <prefix>_rates.csv   t_s + RCONST(i) for every het index in
!                        het_rconst.idx (121 rows) — the SECOND
!                        Update_RCONST's values (post-chain, het rows
!                        LIVE), i.e. exactly what Integrate consumed;
!   <prefix>_inputs.csv  t_s + the State_Het members the halide/uptake
!                        rows read (gate flags, halide composition,
!                        acidity, areas/radii) + the chain module arrays
!                        (K_MT/K_CLD/K_MDL/KaqHMS/KaqHMS2/KHETI_SLA_1)
!                        — the derived-vs-prescribed input table.
!
! States evaluated (one CSV row each):
!   s = 0        "pin": IC + the 6-aerosol-educt pin prefill at the
!                timeline t=0 row — the fresh state the hetd run's
!                first tick actually saw;
!   s = 1..N     every box_states.csv row, name-indexed, fed to the
!                chain VERBATIM (no pin — hetd pins only at t=0) with
!                the timeline row at the SAME t_s (the 600 s box grid is
!                a subgrid of the 60 s timeline grid).  box_states rows
!                are written AFTER ConvertEquivToAlk (kpp_box_driver
!                :770 write at :772), i.e. in restored alkalinity units —
!                precisely the C the next tick's ConvertAlkToEquiv
!                consumes, so the replication is unit-faithful.  (The
!                box t=0 row is the known PRE-pin dump artifact —
!                reservoirs read 0; use s=0 for t=0.)
!
! Matching on the Julia side (julia_runner/drivers/het_row_dump.jl):
! columns are matched by Fortran function name extracted from
! gckpp_Rates.F90's RCONST(<i>) = <Fn>(State_Het) assignments vs the
! YAML het rows' `function` field; inputs columns by timeline-header
! name.
!
! Usage:
!   ./t0_hetrow_dump.exe <species_database.yml> <timeline.csv>
!                        <ic_het_kpp.csv> <educt_pin_kpp.csv>
!                        <species_table.csv> <het_rconst.idx>
!                        <box_states.csv> <out_prefix>
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

PROGRAM t0_hetrow_dump

  USE GcKpp_Precision,  ONLY: dp
  USE GcKpp_Parameters, ONLY: NSPEC
  USE GcKpp_Monitor,    ONLY: SPC_NAMES
  USE gckpp_Global,     ONLY: C, MW, SR_MW, State_Het, K_MT, K_CLD,       &
                               K_MDL, RCONST, TEMP, INV_TEMP, SR_TEMP,    &
                               TEMP_OVER_K300, K300_OVER_TEMP, CON_R,     &
                               FOUR_R_T, FOUR_RGASLATM_T,                 &
                               EIGHT_RSTARG_T, NUMDEN, H2O, RELHUM,       &
                               SUNCOS
  USE gckpp_Initialize, ONLY: Initialize
  USE gckpp_Rates,      ONLY: Update_RCONST
  USE kpp_box_host_glue, ONLY: host_state_init, host_fill_tick,          &
                               Input_Opt, State_Chm, State_Met,          &
                               State_Grid, State_Diag
  USE fullchem_SulfurChemFuncs, ONLY: fullchem_InitSulfurChem,            &
                               fullchem_ConvertAlkToEquiv,                &
                               fullchem_SulfurAqChem,                     &
                               fullchem_SulfurCldChem
  USE fullchem_HetStateFuncs, ONLY: fullChem_SetStateHet
  USE State_Chm_Mod, ONLY: Ind_
  USE ErrCode_Mod,   ONLY: GC_SUCCESS

  IMPLICIT NONE

  !~~~ File units
  INTEGER, PARAMETER :: LU_SPEC = 10   ! species_table.csv
  INTEGER, PARAMETER :: LU_IC   = 11   ! ic_het_kpp.csv
  INTEGER, PARAMETER :: LU_TL   = 14   ! scenario/timeline.csv (all rows)
  INTEGER, PARAMETER :: LU_EDU  = 15   ! educt_pin_kpp.csv
  INTEGER, PARAMETER :: LU_IDX  = 16   ! het_rconst.idx
  INTEGER, PARAMETER :: LU_BS   = 17   ! box_states.csv (all rows)
  INTEGER, PARAMETER :: LU_RAT  = 20   ! <prefix>_rates.csv
  INTEGER, PARAMETER :: LU_INP  = 21   ! <prefix>_inputs.csv

  !~~~ GEOS-Chem physical constants (physconsts.F90; t0_rate_check verbatim)
  REAL(dp), PARAMETER :: RGASLATM_L = 8.2057e-2_dp  ! L atm / (mol K)
  REAL(dp), PARAMETER :: RSTARG_L   = 8.3145e0_dp   ! J / (mol K)

  !~~~ Byte contract: == EXPECTED_TIMELINE_HEADER in kpp_box_driver.F90
  !    (== KPP_TIMELINE_HEADER in het_box.jl) — copied verbatim from
  !    t0_rate_check.F90 (single physical line; -ffree-line-length-none).
  CHARACTER(LEN=*), PARAMETER :: EXPECTED_TIMELINE_HEADER='t_s,suncos,relhum,temp,numden,h2o,natSurface,stratBox,aClArea,aClRadi,aClVol,aIce,aLiq,aWater_1,aWater_2,Br_conc_Cld,Br_conc_SSA,Br_conc_SSC,Br_over_Cl_Cld,Br_over_Cl_SSA,Br_over_Cl_SSC,Cl_conc_Cld,Cl_conc_SSA,Cl_conc_SSC,cldFr,clearFr,frac_Br_CldA,frac_Br_CldC,frac_Br_CldG,frac_Cl_CldA,frac_Cl_CldC,frac_Cl_CldG,frac_HSO3_aq,frac_SALACL,frac_SO3_aq,gamma_HO2,gamma_SO2_TMI,gamma_SO2_H2O2,gamma_SO2_O3,gamma_SO2_NO2,gamma_SO2_CH2O,KaqHMS,KaqHMS2,HBr_theta,HCl_theta,H_conc_LCl,H_conc_SSA,H_conc_SSC,HNO3_theta,HSO3_aq,SO3_aq,HSO3m,SO3mm,TSO3_aq,H_plus,KHETI_SLA_1,KHETI_SLA_2,KHETI_SLA_3,KHETI_SLA_4,KHETI_SLA_5,KHETI_SLA_6,KHETI_SLA_7,KHETI_SLA_8,KHETI_SLA_9,KHETI_SLA_10,KHETI_SLA_11,HSO4_molal,NO3_molal,SO4_molal,pHCloud,pHSSA_1,pHSSA_2,OMOC_POA,OMOC_OPOA,rIce,rLiq,f_Acid_SSA,f_Acid_SSC,f_Alk_SSA,f_Alk_SSC,SSA_is_Alk,SSA_is_Acid,SSC_is_Alk,SSC_is_Acid,xArea_1,xArea_2,xArea_3,xArea_4,xArea_5,xArea_6,xArea_7,xArea_8,xArea_9,xArea_10,xArea_11,xArea_12,xArea_13,xArea_14,xH2O_1,xH2O_2,xH2O_3,xH2O_4,xH2O_5,xH2O_6,xH2O_7,xH2O_8,xH2O_9,xH2O_10,xH2O_11,xH2O_12,xH2O_13,xH2O_14,xRadi_1,xRadi_2,xRadi_3,xRadi_4,xRadi_5,xRadi_6,xRadi_7,xRadi_8,xRadi_9,xRadi_10,xRadi_11,xRadi_12,xRadi_13,xRadi_14,xVol_1,xVol_2,xVol_3,xVol_4,xVol_5,xVol_6,xVol_7,xVol_8,xVol_9,xVol_10,xVol_11,xVol_12,xVol_13,xVol_14,k_cld_1,k_cld_2,k_cld_3,k_cld_4,k_cld_5,k_cld_6,k_mdl'

  !~~~ Timeline canonical slots (t0_rate_check's table; the slots consumed
  !    here are the met columns + T_T)
  INTEGER, PARAMETER :: NTL_COL = 147
  INTEGER, PARAMETER :: MAX_EDUCT = 16
  INTEGER, PARAMETER :: T_T=1, T_SUNCOS=2, T_RELHUM=3, T_TEMP=4, &
                        T_NUMDEN=5, T_H2O=6
  ! capacity: 4-day run = 5761 timeline rows (60 s grid)
  INTEGER, PARAMETER :: NTL_MAX = 20000
  !
  CHARACTER(LEN=32) :: tl_canon(NTL_COL)
  CHARACTER(LEN=32) :: tl_name
  INTEGER :: tl_col(NTL_COL) = 0
  INTEGER :: ncol_tl = 0
  REAL(dp) :: rowbuf(NTL_COL)
  REAL(dp) :: tl_rows(NTL_MAX, NTL_COL)   ! CANONICAL slot order per row
  INTEGER :: n_tl = 0
  !
  ! box_states.csv (name-indexed; capacity 4-day = 577 rows)
  INTEGER, PARAMETER :: NBS_MAX = 5000, NCOL_BS_MAX = NSPEC + 4
  CHARACTER(LEN=32) :: bs_name(NCOL_BS_MAX)
  INTEGER :: bs_col(NSPEC) = 0     ! species index -> CSV column
  INTEGER :: bs_tcol = 0
  INTEGER :: ncol_bs = 0, n_bs = 0
  REAL(dp) :: rb_bs(NCOL_BS_MAX)
  REAL(dp) :: bs_rows(NBS_MAX, NSPEC)  ! SPECIES order per row
  REAL(dp) :: bs_t(NBS_MAX)
  !
  ! het RCONST index table
  INTEGER, PARAMETER :: NIDX_MAX = 512
  INTEGER :: n_idx = 0
  INTEGER :: het_idx(NIDX_MAX)
  !
  ! IC copy (state s=0 reuses it + the pin prefill)
  REAL(dp) :: ic_val(NSPEC)
  !
  ! Educt pin table — the driver's 6b classification verbatim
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
  ! The 14 SetStateHet id_* DATABASE ModelIds (t0_rate_check verbatim)
  INTEGER  :: ssh_id(14)
  CHARACTER(LEN=8), PARAMETER :: ssh_name(14) =                           &
       (/ 'DSTbin1', 'DSTbin2', 'DSTbin3', 'DSTbin4', 'DSTbin5',          &
          'DSTbin6', 'DSTbin7', 'pFe    ', 'SALA   ', 'SALAAL ',          &
          'SALC   ', 'SALCAL ', 'SO2    ', 'SO4    ' /)
  !
  CHARACTER(LEN=512) :: db_path, tl_path, ic_path, ed_path, st_path,     &
                        idx_path, bs_path, out_prefix
  CHARACTER(LEN=2048) :: line
  CHARACTER(LEN=64)  :: nm, ic_name
  INTEGER  :: nargs, ios, i, k, idx, s, r, found
  REAL(dp) :: val, mw_val, trow
  INTEGER  :: chain_rc
  LOGICAL  :: size_res_ignored
  LOGICAL  :: exist

  !------------------------------------------------------------------------
  ! 0. Arguments
  !------------------------------------------------------------------------
  nargs = COMMAND_ARGUMENT_COUNT()
  IF (nargs /= 8) THEN
     PRINT *, 'usage: t0_hetrow_dump.exe <species_database.yml> ' //      &
              '<timeline.csv> <ic_het_kpp.csv> <educt_pin_kpp.csv> ' //   &
              '<species_table.csv> <het_rconst.idx> <box_states.csv> ' // &
              '<out_prefix>'
     STOP 1
  ENDIF
  CALL GET_COMMAND_ARGUMENT(1, db_path)
  CALL GET_COMMAND_ARGUMENT(2, tl_path)
  CALL GET_COMMAND_ARGUMENT(3, ic_path)
  CALL GET_COMMAND_ARGUMENT(4, ed_path)
  CALL GET_COMMAND_ARGUMENT(5, st_path)
  CALL GET_COMMAND_ARGUMENT(6, idx_path)
  CALL GET_COMMAND_ARGUMENT(7, bs_path)
  CALL GET_COMMAND_ARGUMENT(8, out_prefix)
  WRITE(*,'(A)') 't0_hetrow_dump: timeline=' // TRIM(tl_path) //          &
       ' box_states=' // TRIM(bs_path)

  !------------------------------------------------------------------------
  ! 1. Species table -> MW + SR_MW (t0_rate_check section 1 verbatim)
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
  ! 2. Host chain init (t0_rate_check section 2 verbatim)
  !------------------------------------------------------------------------
  INQUIRE(FILE=TRIM(db_path), EXIST=exist)
  IF (.NOT. exist) THEN
     PRINT *, 'ERROR: species database missing: ', TRIM(db_path)
     STOP 1
  ENDIF
  CALL host_state_init(TRIM(db_path))

  CALL fullchem_InitSulfurChem(chain_rc)
  IF (chain_rc /= GC_SUCCESS) THEN
     PRINT *, 'ERROR: fullchem_InitSulfurChem failed, RC=', chain_rc
     STOP 1
  ENDIF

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
  ! 3. Fixed State_Het members (t0_rate_check section 3 verbatim)
  !------------------------------------------------------------------------
  State_Het%TurnOffHetRates = .false.
  State_Het%AVO = 6.022140857e23_dp
  State_Het%PI  = 3.14159265358979d0

  !------------------------------------------------------------------------
  ! 4. Initialize() + het IC (t0_rate_check section 4 verbatim; the IC is
  !    ALSO saved to ic_val for the s=0 pin state)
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
  ic_val = C
  WRITE(*,'(A)') '  IC loaded (KPP index order, molec/cm3) + saved'

  !------------------------------------------------------------------------
  ! 5. Timeline: header name-index + ALL rows, stored in CANONICAL slot
  !    order (the 60 s grid; box_states' 600 s grid is a subgrid)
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
              'EXPECTED_TIMELINE_HEADER (drift)'
     STOP 1
  ENDIF
  CALL build_timeline_index(line)
  DO
     READ(LU_TL,*,IOSTAT=ios) rowbuf(1:ncol_tl)
     IF (ios /= 0) EXIT   ! EOF
     n_tl = n_tl + 1
     IF (n_tl > NTL_MAX) THEN
        PRINT *, 'ERROR: timeline exceeds NTL_MAX=', NTL_MAX; STOP 1
     ENDIF
     DO i = 1, NTL_COL
        tl_rows(n_tl, i) = rowbuf(tl_col(i))
     ENDDO
  ENDDO
  CLOSE(LU_TL)
  IF (n_tl < 1) THEN
     PRINT *, 'ERROR: timeline has no data rows'; STOP 1
  ENDIF
  IF (tl_rows(1, T_T) /= 0.0_dp) THEN
     PRINT *, 'ERROR: timeline first data row is not the t=0 row'
     STOP 1
  ENDIF
  WRITE(*,'(A,I0,A)') '  timeline: ', n_tl, ' rows loaded (canonical order)'

  !------------------------------------------------------------------------
  ! 6. Educt pin table (t0_rate_check section 6 verbatim)
  !------------------------------------------------------------------------
  INQUIRE(FILE=TRIM(ed_path), EXIST=exist)
  IF (.NOT. exist) THEN
     PRINT *, 'ERROR: educt pin table missing: ', TRIM(ed_path)
     STOP 1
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
  ! 6b. het RCONST index table (het_rconst.idx: line 1 = count)
  !------------------------------------------------------------------------
  OPEN(LU_IDX, FILE=TRIM(idx_path), STATUS='old', ACTION='read', IOSTAT=ios)
  IF (ios /= 0) THEN
     PRINT *, 'ERROR: cannot open ', TRIM(idx_path); STOP 1
  ENDIF
  READ(LU_IDX,*,IOSTAT=ios) n_idx
  IF (ios /= 0 .OR. n_idx < 1 .OR. n_idx > NIDX_MAX) THEN
     PRINT *, 'ERROR: het_rconst.idx bad count: ', n_idx; STOP 1
  ENDIF
  DO k = 1, n_idx
     READ(LU_IDX,*,IOSTAT=ios) het_idx(k)
     IF (ios /= 0 .OR. het_idx(k) < 1) THEN
        PRINT *, 'ERROR: het_rconst.idx bad row ', k; STOP 1
     ENDIF
  ENDDO
  CLOSE(LU_IDX)
  WRITE(*,'(A,I0,A)') '  het_rconst.idx: ', n_idx, ' indices loaded'

  !------------------------------------------------------------------------
  ! 6c. box_states.csv: header name-index (t_s + every species BY NAME)
  !------------------------------------------------------------------------
  INQUIRE(FILE=TRIM(bs_path), EXIST=exist)
  IF (.NOT. exist) THEN
     PRINT *, 'ERROR: box_states.csv missing: ', TRIM(bs_path); STOP 1
  ENDIF
  OPEN(LU_BS, FILE=TRIM(bs_path), STATUS='old', ACTION='read', IOSTAT=ios)
  IF (ios /= 0) THEN
     PRINT *, 'ERROR: cannot open ', TRIM(bs_path); STOP 1
  ENDIF
  READ(LU_BS,'(A)') line
  CALL split_csv(line, bs_name, ncol_bs)
  IF (ncol_bs < 2 .OR. ncol_bs > NCOL_BS_MAX) THEN
     PRINT *, 'ERROR: box_states.csv header has ', ncol_bs, ' columns'
     STOP 1
  ENDIF
  DO k = 1, ncol_bs
     IF (TRIM(bs_name(k)) == 't_s') THEN
        IF (bs_tcol /= 0) THEN
           PRINT *, 'ERROR: box_states.csv t_s column repeats'; STOP 1
        ENDIF
        bs_tcol = k
        CYCLE
     ENDIF
     found = 0
     DO i = 1, NSPEC
        IF (TRIM(bs_name(k)) == TRIM(SPC_NAMES(i))) THEN
           found = i
           EXIT
        ENDIF
     ENDDO
     IF (found == 0) THEN
        PRINT *, 'ERROR: box_states.csv column not a species: ',         &
                 TRIM(bs_name(k))
        STOP 1
     ENDIF
     IF (bs_col(found) /= 0) THEN
        PRINT *, 'ERROR: box_states.csv species repeats: ',              &
                 TRIM(bs_name(k))
        STOP 1
     ENDIF
     bs_col(found) = k
  ENDDO
  IF (bs_tcol == 0) THEN
     PRINT *, 'ERROR: box_states.csv has no t_s column'; STOP 1
  ENDIF
  DO i = 1, NSPEC
     IF (bs_col(i) == 0) THEN
        PRINT *, 'ERROR: box_states.csv is missing species ',            &
                 TRIM(SPC_NAMES(i))
        STOP 1
     ENDIF
  ENDDO
  DO
     READ(LU_BS,*,IOSTAT=ios) rb_bs(1:ncol_bs)
     IF (ios /= 0) EXIT   ! EOF
     n_bs = n_bs + 1
     IF (n_bs > NBS_MAX) THEN
        PRINT *, 'ERROR: box_states.csv exceeds NBS_MAX=', NBS_MAX; STOP 1
     ENDIF
     bs_t(n_bs) = rb_bs(bs_tcol)
     DO i = 1, NSPEC
        bs_rows(n_bs, i) = rb_bs(bs_col(i))
     ENDDO
  ENDDO
  CLOSE(LU_BS)
  WRITE(*,'(A,I0,A)') '  box_states: ', n_bs, ' rows loaded (name-indexed)'

  !------------------------------------------------------------------------
  ! 6d. Output headers
  !------------------------------------------------------------------------
  OPEN(LU_RAT, FILE=TRIM(out_prefix) // '_rates.csv', STATUS='replace',  &
       ACTION='write', IOSTAT=ios)
  IF (ios /= 0) THEN
     PRINT *, 'ERROR: cannot open rates output'; STOP 1
  ENDIF
  WRITE(LU_RAT,'(A)',ADVANCE='no') 't_s'
  DO k = 1, n_idx
     WRITE(LU_RAT,'(A,I0,A)',ADVANCE='no') ',r_', het_idx(k)
  ENDDO
  WRITE(LU_RAT,'(A)') ''

  OPEN(LU_INP, FILE=TRIM(out_prefix) // '_inputs.csv', STATUS='replace', &
       ACTION='write', IOSTAT=ios)
  IF (ios /= 0) THEN
     PRINT *, 'ERROR: cannot open inputs output'; STOP 1
  ENDIF
  WRITE(LU_INP,'(A)') 't_s,state,f_Alk_SSA,f_Alk_SSC,f_Acid_SSA,' //     &
       'f_Acid_SSC,SSA_is_Alk,SSA_is_Acid,SSC_is_Alk,SSC_is_Acid,' //    &
       'Br_conc_SSA,Br_conc_SSC,Cl_conc_SSA,Cl_conc_SSC,' //             &
       'Br_over_Cl_SSA,Br_over_Cl_SSC,Br_over_Cl_Cld,Cl_conc_Cld,' //    &
       'Br_conc_Cld,frac_Br_CldA,frac_Br_CldC,frac_Br_CldG,' //          &
       'H_conc_SSA,H_conc_SSC,H_conc_LCl,pHSSA_1,pHCloud,H_plus,' //     &
       'aClArea,aClRadi,xArea_11,xArea_12,xRadi_11,xRadi_12,' //          &
       'cldFr,clearFr,HBr_theta,HCl_theta,HNO3_theta,' //                 &
       'k_mt_1,k_mt_2,k_mt_3,k_mt_4,k_mt_5,k_mt_6,' //                    &
       'k_cld_1,k_cld_2,k_cld_3,k_cld_4,k_cld_5,k_cld_6,' //              &
       'k_mdl,kaqhms,kaqhms2,kheti_sla_1'

  !------------------------------------------------------------------------
  ! 7. THE STATE LOOP (s = 0: IC+pin at t=0; s = 1..n_bs: box rows at
  !    their own t, NO pin — hetd pins only at t=0)
  !------------------------------------------------------------------------
  DO s = 0, n_bs

     ! ---- (1) state assembly
     IF (s == 0) THEN
        C(1:NSPEC) = ic_val(1:NSPEC)
        DO k = 1, n_educt
           C(educt_idx(k)) = educt_val(k)
        ENDDO
        trow = 0.0_dp
     ELSE
        C(1:NSPEC) = bs_rows(s, 1:NSPEC)
        trow = bs_t(s)
     ENDIF

     ! ---- (2) timeline row at the SAME t (the 600 s box grid is a
     !          subgrid of the 60 s timeline grid; exact match expected)
     r = 0
     DO i = 1, n_tl
        IF (ABS(tl_rows(i, T_T) - trow) <= 1.0e-6_dp) THEN
           r = i
           EXIT
        ENDIF
     ENDDO
     IF (r == 0) THEN
        PRINT *, 'ERROR: no timeline row at t = ', trow; STOP 1
     ENDIF

     ! ---- (3) met globals (t0_rate_check step 7.1 verbatim)
     CALL fill_met_globals(tl_rows(r,T_TEMP), tl_rows(r,T_NUMDEN),        &
                           tl_rows(r,T_H2O), tl_rows(r,T_RELHUM),         &
                           tl_rows(r,T_SUNCOS))

     ! ---- (4) host state (glue): the CANONICAL-order timeline row +
     !          Species%Conc identity from C
     CALL host_fill_tick(tl_rows(r,1:NTL_COL), C)

     ! ---- (5) the real chain (t0_rate_check step 7.4 verbatim)
     CALL fullchem_ConvertAlkToEquiv()

     CALL fullchem_SulfurAqChem( I=1,          J=1,          L=1,         &
          Input_Opt=Input_Opt, State_Chm=State_Chm,                       &
          State_Grid=State_Grid, State_Met=State_Met, RC=chain_rc )
     IF (chain_rc /= GC_SUCCESS) THEN
        PRINT *, 'ERROR: SulfurAqChem failed at state ', s,               &
                 ' (t=', trow, '), RC=', chain_rc
        STOP 1
     ENDIF

     CALL fullchem_SulfurCldChem( I=1,         J=1,         L=1,          &
          Input_Opt=Input_Opt, State_Chm=State_Chm,                       &
          State_Diag=State_Diag, State_Grid=State_Grid,                   &
          State_Met=State_Met, size_res=size_res_ignored, RC=chain_rc )
     IF (chain_rc /= GC_SUCCESS) THEN
        PRINT *, 'ERROR: SulfurCldChem (SET_SO2) failed at state ', s,    &
                 ' (t=', trow, '), RC=', chain_rc
        STOP 1
     ENDIF

     State_Chm%fupdateHOBr(1,1,1) = 1.0
     State_Chm%fupdateHOCl(1,1,1) = 1.0

     CALL fullChem_SetStateHet( I=1,          J=1,          L=1,          &
          id_DSTbin1=ssh_id(1),  id_DSTbin2=ssh_id(2),                    &
          id_DSTbin3=ssh_id(3),  id_DSTbin4=ssh_id(4),                    &
          id_DSTbin5=ssh_id(5),  id_DSTbin6=ssh_id(6),                    &
          id_DSTbin7=ssh_id(7),  id_pFe=ssh_id(8),                        &
          id_SALA=ssh_id(9),     id_SALAAL=ssh_id(10),                    &
          id_SALC=ssh_id(11),    id_SALCAL=ssh_id(12),                    &
          id_SO2=ssh_id(13),     id_SO4=ssh_id(14),                       &
          Input_Opt=Input_Opt, State_Chm=State_Chm,                       &
          State_Met=State_Met, H=State_Het, RC=chain_rc )
     IF (chain_rc /= GC_SUCCESS) THEN
        PRINT *, 'ERROR: SetStateHet failed at state ', s,                &
                 ' (t=', trow, '), RC=', chain_rc
        STOP 1
     ENDIF

     ! ---- (6) the SECOND Update_RCONST (post-chain: het rows LIVE —
     !          exactly the RCONST Integrate consumed at this tick)
     CALL Update_RCONST(C)

     ! ---- (7) non-finite guard on the dumped indices
     DO k = 1, n_idx
        IF (RCONST(het_idx(k)) /= RCONST(het_idx(k)) .OR.                 &
             ABS(RCONST(het_idx(k))) > HUGE(1.0_dp)) THEN
           PRINT *, 'ERROR: non-finite RCONST(', het_idx(k),               &
                    ') at state ', s, ' (t=', trow, ')'
           STOP 1
        ENDIF
     ENDDO

     ! ---- (8) archive rows
     WRITE(LU_RAT,'(ES24.16)',ADVANCE='no') trow
     DO k = 1, n_idx
        WRITE(LU_RAT,'(A,ES24.16)',ADVANCE='no') ',', RCONST(het_idx(k))
     ENDDO
     WRITE(LU_RAT,'(A)') ''

     WRITE(LU_INP,'(ES24.16,A,I0)',ADVANCE='no') trow, ',', s
     CALL inp_real(State_Het%f_Alk_SSA)
     CALL inp_real(State_Het%f_Alk_SSC)
     CALL inp_real(State_Het%f_Acid_SSA)
     CALL inp_real(State_Het%f_Acid_SSC)
     CALL inp_bool(State_Het%SSA_is_Alk)
     CALL inp_bool(State_Het%SSA_is_Acid)
     CALL inp_bool(State_Het%SSC_is_Alk)
     CALL inp_bool(State_Het%SSC_is_Acid)
     CALL inp_real(State_Het%Br_conc_SSA)
     CALL inp_real(State_Het%Br_conc_SSC)
     CALL inp_real(State_Het%Cl_conc_SSA)
     CALL inp_real(State_Het%Cl_conc_SSC)
     CALL inp_real(State_Het%Br_over_Cl_SSA)
     CALL inp_real(State_Het%Br_over_Cl_SSC)
     CALL inp_real(State_Het%Br_over_Cl_Cld)
     CALL inp_real(State_Het%Cl_conc_Cld)
     CALL inp_real(State_Het%Br_conc_Cld)
     CALL inp_real(State_Het%frac_Br_CldA)
     CALL inp_real(State_Het%frac_Br_CldC)
     CALL inp_real(State_Het%frac_Br_CldG)
     CALL inp_real(State_Het%H_conc_SSA)
     CALL inp_real(State_Het%H_conc_SSC)
     CALL inp_real(State_Het%H_conc_LCl)
     CALL inp_real(State_Het%pHSSA(1))
     CALL inp_real(State_Het%pHCloud)
     CALL inp_real(State_Het%H_plus)
     CALL inp_real(State_Het%aClArea)
     CALL inp_real(State_Het%aClRadi)
     CALL inp_real(State_Het%xArea(11))
     CALL inp_real(State_Het%xArea(12))
     CALL inp_real(State_Het%xRadi(11))
     CALL inp_real(State_Het%xRadi(12))
     CALL inp_real(State_Het%cldFr)
     CALL inp_real(State_Het%clearFr)
     CALL inp_real(State_Het%HBr_theta)
     CALL inp_real(State_Het%HCl_theta)
     CALL inp_real(State_Het%HNO3_theta)
     DO i = 1, 6
        CALL inp_real(K_MT(i))
     ENDDO
     DO i = 1, 6
        CALL inp_real(K_CLD(i))
     ENDDO
     CALL inp_real(K_MDL)
     CALL inp_real(State_Het%KaqHMS)
     CALL inp_real(State_Het%KaqHMS2)
     CALL inp_real(State_Chm%KHETI_SLA(1,1,1,1))
     WRITE(LU_INP,'(A)') ''

  ENDDO   ! state loop

  CLOSE(LU_RAT)
  CLOSE(LU_INP)
  WRITE(*,'(A,I0,A)') 'HETROW DUMP COMPLETE: ', n_bs + 1,                 &
       ' states -> ', TRIM(out_prefix) // '_{rates,inputs}.csv'

CONTAINS

  !~~~ archive helpers: append ',<value>' to the inputs CSV (the leading
  !    comma lives here so the t_s/state prefix needs no special case)
  SUBROUTINE inp_real(v)
    REAL(dp), INTENT(IN) :: v
    WRITE(LU_INP,'(A,ES24.16)',ADVANCE='no') ',', v
  END SUBROUTINE inp_real

  SUBROUTINE inp_bool(v)
    LOGICAL, INTENT(IN) :: v
    IF (v) THEN
       WRITE(LU_INP,'(A,I1)',ADVANCE='no') ',', 1
    ELSE
       WRITE(LU_INP,'(A,I1)',ADVANCE='no') ',', 0
    ENDIF
  END SUBROUTINE inp_bool

  !~~~ Timeline helpers — t0_rate_check's versions verbatim
  SUBROUTINE split_csv(str, names, n)
    CHARACTER(LEN=*), INTENT(IN)  :: str
    CHARACTER(LEN=*), INTENT(OUT) :: names(:)
    INTEGER, INTENT(OUT)          :: n
    INTEGER :: ia, ib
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
    CHARACTER(LEN=*), INTENT(IN) :: header_line
    CHARACTER(LEN=32) :: hname(NTL_COL)
    INTEGER :: p, s2, found2, ncanon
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
       found2 = 0
       DO s2 = 1, NTL_COL
          IF (TRIM(hname(p)) == TRIM(tl_canon(s2))) THEN
             found2 = s2
             EXIT
          ENDIF
       ENDDO
       IF (found2 == 0) THEN
          PRINT *, 'ERROR: timeline column ', TRIM(hname(p)),            &
                   ' is not a known column'
          STOP 1
       ENDIF
       IF (tl_col(found2) /= 0) THEN
          PRINT *, 'ERROR: timeline column ', TRIM(hname(p)),            &
                   ' appears more than once'; STOP 1
       ENDIF
       tl_col(found2) = p
    ENDDO
    DO s2 = 1, NTL_COL
       IF (tl_col(s2) == 0) THEN
          PRINT *, 'ERROR: expected timeline column ',                   &
                   TRIM(tl_canon(s2)), ' is missing from the header'
          STOP 1
       ENDIF
    ENDDO
  END SUBROUTINE build_timeline_index

  SUBROUTINE fill_met_globals(temp_in, numden_in, h2o_in, relhum_in, suncos_in)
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

END PROGRAM t0_hetrow_dump
