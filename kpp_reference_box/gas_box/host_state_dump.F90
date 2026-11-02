!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! KPP reference box (Phase-2 Task 3) — host_state_dump helper program.
!
! Small pytest-driven test program (NOT a box integration — no ODE solve,
! no srun): constructs the host state via the real glue module
! (kpp_box_host_glue), fills ONE tick from
!   - the first data row (the explicit t=0 row) of the scenario timeline,
!   - gen/ic_het_kpp.csv (het-mode IC, molec/cm3),
! and prints a stable stdout contract the test asserts against:
!
!   SO2_conc= <fp4 value>       <- must equal C_SO2 from the IC CSV
!                                 (molec/cm3 identity mapping; classic
!                                 chemistry-block units)
!   FRLAND= <fp4 value>         <- constructed 0.0 (marine box)
!   SWITCH ITS_A_FULLCHEM_SIM=T ... the 6 logical switches + 2 Do_SulfateMod
!   SWITCH GAMMA_HO2= <fp4>     <- 7th switch, per-tick from the timeline
!   NAN_SCAN=PASS               <- every filled state value is finite
!
! Timeline re-read is BY NAME (the same contract as the driver's
! build_timeline_index): the canonical T_* slots come from the glue module;
! only the slots host_fill_tick consumes are resolved here, the rest of
! tl(:) stays 0 (inert — host_fill_tick never reads them).  The header
! itself is byte-gated inside kpp_box_driver.F90, so name drift aborts
! loudly here rather than silently mis-slotting.
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

PROGRAM host_state_dump

  USE GcKpp_Precision,  ONLY: dp
  USE GcKpp_Parameters, ONLY: NSPEC
  USE Precision_Mod,    ONLY: fp
  USE State_Chm_Mod,    ONLY: Ind_
  USE kpp_box_host_glue, ONLY: host_state_init, host_fill_tick,          &
                               Input_Opt, State_Chm, State_Met,          &
                               NAERO_BIN,                                &
                               T_SUNCOS, T_TEMP, T_NUMDEN, T_STRATBOX,   &
                               T_ACLAREA, T_ACLRADI, T_AICE, T_ALIQ,     &
                               T_CLDFR, T_GAMMA_HO2, T_OMOC_POA,         &
                               T_OMOC_OPOA, T_XAREA, T_XH2O, T_XRADI

  IMPLICIT NONE

  INTEGER, PARAMETER :: NTL_COL = 147          ! timeline canonical slots
  INTEGER, PARAMETER :: NNEED   = 12 + 3*NAERO_BIN  ! slots resolved here
  INTEGER, PARAMETER :: LINEMAX = 2048

  CHARACTER(LEN=512) :: db_path, tl_path, ic_path
  CHARACTER(LEN=LINEMAX) :: line
  CHARACTER(LEN=64)  :: tok(NTL_COL)
  CHARACTER(LEN=32)  :: nm
  CHARACTER(LEN=32)  :: need_name(NNEED)
  INTEGER            :: need_slot(NNEED), col(NNEED)
  INTEGER            :: nargs, ios, i, j, n, ntok, idx, id_so2, nchk
  REAL(dp)           :: tl(NTL_COL), temp_c(NSPEC), val
  REAL(fp)           :: x
  LOGICAL            :: all_finite

  !------------------------------------------------------------------------
  ! 0. Arguments: species db path, timeline path, IC path
  !------------------------------------------------------------------------
  nargs = COMMAND_ARGUMENT_COUNT()
  IF ( nargs /= 3 ) THEN
     PRINT *, 'usage: host_state_dump <species_database.yml> '//         &
              '<timeline.csv> <ic_kpp.csv>'
     STOP 1
  ENDIF
  CALL GET_COMMAND_ARGUMENT( 1, db_path )
  CALL GET_COMMAND_ARGUMENT( 2, tl_path )
  CALL GET_COMMAND_ARGUMENT( 3, ic_path )

  !------------------------------------------------------------------------
  ! 1. Timeline minimal re-read: resolve the slots host_fill_tick consumes
  !    BY NAME in the header, then take the FIRST data row (t=0).
  !------------------------------------------------------------------------
  i = 0
  i = i + 1;  need_name(i) = 'suncos';      need_slot(i) = T_SUNCOS
  i = i + 1;  need_name(i) = 'temp';        need_slot(i) = T_TEMP
  i = i + 1;  need_name(i) = 'numden';      need_slot(i) = T_NUMDEN
  i = i + 1;  need_name(i) = 'stratBox';    need_slot(i) = T_STRATBOX
  i = i + 1;  need_name(i) = 'aClArea';     need_slot(i) = T_ACLAREA
  i = i + 1;  need_name(i) = 'aClRadi';     need_slot(i) = T_ACLRADI
  i = i + 1;  need_name(i) = 'aIce';        need_slot(i) = T_AICE
  i = i + 1;  need_name(i) = 'aLiq';        need_slot(i) = T_ALIQ
  i = i + 1;  need_name(i) = 'cldFr';       need_slot(i) = T_CLDFR
  i = i + 1;  need_name(i) = 'gamma_HO2';   need_slot(i) = T_GAMMA_HO2
  i = i + 1;  need_name(i) = 'OMOC_POA';    need_slot(i) = T_OMOC_POA
  i = i + 1;  need_name(i) = 'OMOC_OPOA';   need_slot(i) = T_OMOC_OPOA
  DO n = 1, NAERO_BIN
     WRITE( nm, '(A,I0)' ) 'xArea_', n
     i = i + 1;  need_name(i) = TRIM(nm);  need_slot(i) = T_XAREA + n - 1
     WRITE( nm, '(A,I0)' ) 'xH2O_',  n
     i = i + 1;  need_name(i) = TRIM(nm);  need_slot(i) = T_XH2O  + n - 1
     WRITE( nm, '(A,I0)' ) 'xRadi_', n
     i = i + 1;  need_name(i) = TRIM(nm);  need_slot(i) = T_XRADI + n - 1
  ENDDO
  IF ( i /= NNEED ) THEN
     PRINT *, 'host_state_dump: need-table assembly mismatch', i, NNEED
     STOP 1
  ENDIF

  OPEN( 10, FILE=TRIM(tl_path), STATUS='OLD', ACTION='READ', IOSTAT=ios )
  IF ( ios /= 0 ) THEN
     PRINT *, 'host_state_dump: cannot open timeline: ', TRIM(tl_path)
     STOP 1
  ENDIF
  READ( 10, '(A)', IOSTAT=ios ) line          ! header
  IF ( ios /= 0 ) THEN
     PRINT *, 'host_state_dump: timeline header read failed'
     STOP 1
  ENDIF
  CALL split_csv( line, NTL_COL, tok, ntok )
  col = 0
  DO i = 1, NNEED
     DO j = 1, ntok
        IF ( TRIM(tok(j)) == TRIM(need_name(i)) ) THEN
           col(i) = j
           EXIT
        ENDIF
     ENDDO
     IF ( col(i) == 0 ) THEN
        PRINT *, 'host_state_dump: timeline column missing: ',           &
                 TRIM( need_name(i) )
        STOP 1
     ENDIF
  ENDDO

  READ( 10, '(A)', IOSTAT=ios ) line          ! first data row = t=0
  IF ( ios /= 0 ) THEN
     PRINT *, 'host_state_dump: timeline data-row read failed'
     STOP 1
  ENDIF
  CLOSE( 10 )
  CALL split_csv( line, NTL_COL, tok, ntok )
  tl = 0.0_dp
  DO i = 1, NNEED
     IF ( col(i) > ntok ) THEN
        PRINT *, 'host_state_dump: timeline row shorter than header'
        STOP 1
     ENDIF
     READ( tok(col(i)), *, IOSTAT=ios ) val
     IF ( ios /= 0 ) THEN
        PRINT *, 'host_state_dump: bad timeline value for ',             &
                 TRIM( need_name(i) ), ': ', TRIM( tok(col(i)) )
        STOP 1
     ENDIF
     tl( need_slot(i) ) = val
  ENDDO

  !------------------------------------------------------------------------
  ! 2. IC: gen/ic_het_kpp.csv rows 'kpp_index,kpp_name,value'
  !------------------------------------------------------------------------
  temp_c = 0.0_dp
  OPEN( 11, FILE=TRIM(ic_path), STATUS='OLD', ACTION='READ', IOSTAT=ios )
  IF ( ios /= 0 ) THEN
     PRINT *, 'host_state_dump: cannot open IC csv: ', TRIM(ic_path)
     STOP 1
  ENDIF
  READ( 11, '(A)', IOSTAT=ios ) line          ! header line
  n = 0
  DO
     READ( 11, *, IOSTAT=ios ) idx, nm, val
     IF ( ios /= 0 ) EXIT
     IF ( idx < 1 .OR. idx > NSPEC ) THEN
        PRINT *, 'host_state_dump: IC kpp_index out of range: ', idx
        STOP 1
     ENDIF
     temp_c(idx) = val
     n = n + 1
  ENDDO
  CLOSE( 11 )
  IF ( n /= NSPEC ) THEN
     PRINT *, 'host_state_dump: IC rows = ', n, ', want NSPEC = ', NSPEC
     STOP 1
  ENDIF

  !------------------------------------------------------------------------
  ! 3. Construct + fill the host state (the module under test)
  !------------------------------------------------------------------------
  CALL host_state_init( TRIM(db_path) )
  CALL host_fill_tick( tl, temp_c )

  !------------------------------------------------------------------------
  ! 4. stdout contract
  !------------------------------------------------------------------------
  id_so2 = Ind_( 'SO2' )
  IF ( id_so2 <= 0 ) THEN
     PRINT *, 'host_state_dump: Ind_("SO2") = ', id_so2
     STOP 1
  ENDIF

  PRINT '(A,ES22.14)', 'SO2_conc=', State_Chm%Species(id_so2)%Conc(1,1,1)
  PRINT '(A,ES13.6)',  'FRLAND=',  State_Met%FRLAND(1,1)

  PRINT '(A,L1)', 'SWITCH ITS_A_FULLCHEM_SIM=',   Input_Opt%ITS_A_FULLCHEM_SIM
  PRINT '(A,L1)', 'SWITCH LCONV=',                Input_Opt%LCONV
  PRINT '(A,L1)', 'SWITCH LMETALCATSO2=',         Input_Opt%LMETALCATSO2
  PRINT '(A,L1)', 'SWITCH LPSCCHEM=',             Input_Opt%LPSCCHEM
  PRINT '(A,L1)', 'SWITCH LWETD=',                Input_Opt%LWETD
  PRINT '(A,L1)', 'SWITCH TurnOffHetRates=',      Input_Opt%TurnOffHetRates
  PRINT '(A,ES13.6)', 'SWITCH GAMMA_HO2=',        Input_Opt%GAMMA_HO2
  PRINT '(A,L1)', 'SWITCH Do_SulfateMod_SeaSalt=',                                &
       State_Chm%Do_SulfateMod_SeaSalt
  PRINT '(A,L1)', 'SWITCH Do_SulfateMod_Cld=',                                    &
       State_Chm%Do_SulfateMod_Cld

  ! Observational (no gate): the constructed met block.
  PRINT '(A,ES19.12)', 'OBS AIRNUMDEN=', State_Met%AIRNUMDEN(1,1,1)
  PRINT '(A,ES19.12)', 'OBS AIRDEN=',    State_Met%AIRDEN(1,1,1)
  PRINT '(A,ES19.12)', 'OBS PMID_DRY=',  State_Met%PMID_DRY(1,1,1)
  PRINT '(A,ES13.6)',  'OBS T=',         State_Met%T(1,1,1)
  PRINT '(A,ES13.6)',  'OBS CLDF=',      State_Met%CLDF(1,1,1)
  PRINT '(A,ES13.6)',  'OBS SUNCOS=',    State_Met%SUNCOS(1,1)
  PRINT '(A,I0)',      'OBS nSpecies=',  State_Chm%nSpecies
  PRINT '(A,I0)',      'OBS nAeroType=', State_Chm%nAeroType

  !------------------------------------------------------------------------
  ! 5. NaN scan over every filled State_Met/State_Chm/Species value
  !------------------------------------------------------------------------
  all_finite = .TRUE.
  nchk = 0

  CALL check( State_Met%T(1,1,1),          'Met%T' )
  CALL check( State_Met%SUNCOS(1,1),       'Met%SUNCOS' )
  CALL check( State_Met%CLDF(1,1,1),       'Met%CLDF' )
  CALL check( State_Met%QI(1,1,1),         'Met%QI' )
  CALL check( State_Met%QL(1,1,1),         'Met%QL' )
  CALL check( State_Met%FRLAND(1,1),       'Met%FRLAND' )
  CALL check( State_Met%FROCEAN(1,1),      'Met%FROCEAN' )
  CALL check( State_Met%U(1,1,1),          'Met%U' )
  CALL check( State_Met%V(1,1,1),          'Met%V' )
  CALL check( State_Met%OMEGA(1,1,1),      'Met%OMEGA' )
  CALL check( State_Met%AIRDEN(1,1,1),     'Met%AIRDEN' )
  CALL check( State_Met%AIRNUMDEN(1,1,1),  'Met%AIRNUMDEN' )
  CALL check( State_Met%AIRVOL(1,1,1),     'Met%AIRVOL' )
  CALL check( State_Met%PMID_DRY(1,1,1),   'Met%PMID_DRY' )
  CALL check( State_Met%AD(1,1,1),         'Met%AD' )

  DO n = 1, NAERO_BIN
     WRITE( nm, '(A,I0)' ) 'Chm%AeroArea(', n
     CALL check( State_Chm%AeroArea(1,1,1,n),    TRIM(nm)//')' )
     WRITE( nm, '(A,I0)' ) 'Chm%AeroRadi(', n
     CALL check( State_Chm%AeroRadi(1,1,1,n),    TRIM(nm)//')' )
     WRITE( nm, '(A,I0)' ) 'Chm%AeroH2O(', n
     CALL check( State_Chm%AeroH2O(1,1,1,n),     TRIM(nm)//')' )
     WRITE( nm, '(A,I0)' ) 'Chm%WetAeroArea(', n
     CALL check( State_Chm%WetAeroArea(1,1,1,n), TRIM(nm)//')' )
  ENDDO
  CALL check( State_Chm%ACLArea(1,1,1),    'Chm%ACLArea' )
  CALL check( State_Chm%ACLRadi(1,1,1),    'Chm%ACLRadi' )
  CALL check( State_Chm%OMOC_POA(1,1),     'Chm%OMOC_POA' )
  CALL check( State_Chm%OMOC_OPOA(1,1),    'Chm%OMOC_OPOA' )
  CALL check( State_Chm%isCloud(1,1,1),    'Chm%isCloud' )
  CALL check( State_Chm%pHCloud(1,1,1),    'Chm%pHCloud' )
  CALL check( State_Chm%HPlusCloud(1,1,1), 'Chm%HPlusCloud' )
  CALL check( State_Chm%FeIII_A(1,1,1),    'Chm%FeIII_A' )
  CALL check( State_Chm%MnII_A(1,1,1),     'Chm%MnII_A' )
  CALL check( State_Chm%FeIII_AMAX(1,1,1), 'Chm%FeIII_AMAX' )
  CALL check( State_Chm%MnII_AMAX(1,1,1),  'Chm%MnII_AMAX' )
  CALL check( State_Chm%SSAlk(1,1,1,1),    'Chm%SSAlk1' )
  CALL check( State_Chm%SSAlk(1,1,1,2),    'Chm%SSAlk2' )
  ! STATE_PSC is the one REAL(f4) State_Chm member (hardcoded f4 in
  ! state_chm_mod, NOT fp): widen losslessly 4->8 byte for check() under
  ! the fp8 closure (ruling A, 2026-11-03).
  CALL check( REAL(State_Chm%STATE_PSC(1,1,1), KIND=fp),  'Chm%STATE_PSC' )
  DO n = 1, 11
     WRITE( nm, '(A,I0)' ) 'Chm%KHETI_SLA(', n
     CALL check( State_Chm%KHETI_SLA(1,1,1,n), TRIM(nm)//')' )
  ENDDO
  DO n = 1, State_Chm%nSpecies
     WRITE( nm, '(A,I0)' ) 'Species(', n
     CALL check( State_Chm%Species(n)%Conc(1,1,1), TRIM(nm)//')' )
  ENDDO

  IF ( all_finite ) THEN
     PRINT '(A,I0,A)', 'NAN_SCAN=PASS (', nchk, ' values checked)'
  ELSE
     PRINT '(A,I0,A)', 'NAN_SCAN=FAIL (', nchk, ' values checked)'
     STOP 1
  ENDIF

  PRINT '(A)', 'DUMP COMPLETE'

CONTAINS

  ! Simple comma splitter (the timeline/IC csvs carry no quoted fields).
  SUBROUTINE split_csv( s, maxtok, toks, nout )
    CHARACTER(LEN=*), INTENT(IN)  :: s
    INTEGER,           INTENT(IN)  :: maxtok
    CHARACTER(LEN=64), INTENT(OUT) :: toks(maxtok)
    INTEGER,           INTENT(OUT) :: nout
    INTEGER :: a, b
    toks = ''
    nout = 0
    a = 1
    DO
       b = INDEX( s(a:), ',' )
       IF ( b == 0 ) EXIT
       IF ( nout < maxtok ) THEN
          nout = nout + 1
          toks(nout) = ADJUSTL( s(a:a+b-2) )
       ENDIF
       a = a + b
    ENDDO
    IF ( LEN_TRIM( s(a:) ) > 0 .AND. nout < maxtok ) THEN
       nout = nout + 1
       toks(nout) = ADJUSTL( s(a:) )
    ENDIF
  END SUBROUTINE split_csv

  ! NaN/Inf probe; flags the program-level all_finite on failure.
  SUBROUTINE check( v, label )
    REAL(fp),          INTENT(IN) :: v
    CHARACTER(LEN=*),  INTENT(IN) :: label
    nchk = nchk + 1
    IF ( .NOT. ( v == v ) .OR. ABS( v ) > HUGE( v ) ) THEN
       PRINT *, 'NAN_SCAN offender: ', TRIM(label), ' = ', v
       all_finite = .FALSE.
    ENDIF
  END SUBROUTINE check

END PROGRAM host_state_dump
