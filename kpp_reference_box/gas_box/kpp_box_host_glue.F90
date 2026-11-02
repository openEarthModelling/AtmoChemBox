!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! KPP reference box (Phase-2 Task 3) — host-state glue module.
!
! Constructs and per-tick refreshes the GEOS-Chem host state objects
! (Input_Opt / State_Chm / State_Met / State_Grid / State_Diag, single box
! I=J=L=1) that the real 14.8.0 het chain consumes:
!
!   fullchem_ConvertAlkToEquiv -> fullchem_SulfurAqChem [K_MT]
!                             -> fullchem_SulfurCldChem -> SET_SO2 [K_CLD]
!                             -> fullChem_SetStateHet            (Task 4 wiring)
!
! Frozen interface (Tasks 4/5 depend on these signatures):
!   SUBROUTINE host_state_init(species_db_path)   ! one-time construction
!   SUBROUTINE host_fill_tick(tl, temp_c)         ! per 60 s tick refresh
!   module variables: Input_Opt, State_Chm, State_Met, State_Grid, State_Diag
!
! tl(:) is the driver's canonical 147-slot timeline row (column constants
! T_* below mirror kpp_box_driver.F90 :193-229 — the header itself is
! byte-gated there against the Julia export, so the two tables cannot
! drift apart silently).  temp_c(:) is the KPP species vector C(1:NSPEC)
! in molec/cm3 (gckpp dp kind).
!
! The closure compiles at the CLASSIC-DEFAULT fp=8 (-DUSE_REAL8 in HOSTOPT
! since Task 4, controller ruling 2026-11-03): upstream GC-ConfigureClassic
! .cmake:56 sets USE_REAL8 ON, and the Fortran het chain files pass host
! actuals into REAL(dp) dummies, which gfortran rejects at fp=4.  dp -> fp
! assignments below are therefore exact (both 8-byte); the dump test's 1e-6
! gates remain as conservative upper bounds.  (Task 1's fp=4 claim was an
! external-statement error, corrected with the Task-4 probe evidence.)
!
! Species unit contract (T3 review ruling 2026-11-03, remedy A):
! State_Chm%Species stores MOLEC/CM3 IDENTITY from the KPP vector —
!     Species(dbid(k))%Conc(1,1,1) = temp_c(k)
! The classic chemistry block runs Species%Conc in molec/cm3 (converted in
! place by Convert_Spc_Units before chemistry: fullchem_mod.F90 :429
! comment / :898 / :944), and both driven entry points execute inside that
! block: SET_SO2 multiplies Conc by CNVFAC = 1e3*AIRMW/(RHO*AVO)
! !mcl/cm3->v/v (SulfurChemFuncs :1024; SO20 = Conc*CNVFAC :1025) and
! divides K_CLD(6) by raw Conc (:1394).  The CVF factor at :508 belongs to
! fullchem_HetDropChem — a path the box never calls.
!
! NOT filled here (each a deliberate, disclosed omission):
!   - State_Chm%KHETI_SLA: classic computes it in GeosCore/ucx_mod.F90
!     (outside the vendored closure); fullChem_SetStateHet only COPIES
!     State_Chm%KHETI_SLA(I,J,L,1:11) into State_Het (:811).  FILLED HERE
!     since Task 4 (T3-review handoff item 1, preferred home: one more
!     State_Chm field from tl, so the t0 program gets it for free): the 11
!     timeline KHETI_SLA_1..11 columns, applied before the chain runs so
!     the SetStateHet copy at :811 sees them.
!   - State_Chm%QQ3D: allocated only under #ifdef LUO_WETDEP (undefined
!     here — the pointer stays unassociated).  The SET_SO2 dereference is
!     SWITCH-gated, Is_QQ3D = (LWETD .or. LCONV) (SulfurChemFuncs
!     :1048-:1054): both switches are pinned .FALSE. in host_state_init,
!     which is what makes the unassociated pointer safe — flipping either
!     switch in a LUO_WETDEP build would segfault.  Do not fill QQ3D.
!   - State_Chm%HSO3_AQ/SO3_AQ/FeIII_A/... *chain outputs*: SET_SO2 and
!     SetStateHet own them; host_fill_tick zeroes them pre-chain only.
!   - State_Chm%fupdateHOBr/HOCl: set by the Task-4 chain (post-
!     SulfurCldChem), not the glue.
!   - State_Diag: no live deref in any entry file (only a commented
!     History block) — a default-initialized DgnState is the minimal body.
!   - HENRY_K0/HENRY_CR (gckpp_Global): FILLED HERE since Task 4 (ruling C,
!     2026-11-03): classic fullchem_mod.F90:3726-3734 parity — the species-
!     database Henry constants pushed into the gckpp arrays in
!     host_state_init.  CALC_KH hard-fails RC=-999 on K0=0, so the gckpp
!     zero default would abort SetStateHet at t=0.
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

MODULE kpp_box_host_glue

  USE GcKpp_Precision,    ONLY: dp
  USE GcKpp_Parameters,   ONLY: NSPEC
  USE GcKpp_Monitor,      ONLY: SPC_NAMES      ! species names live in Monitor
  USE gckpp_Global,       ONLY: HENRY_K0, HENRY_CR  ! filled here (ruling C)
  USE Precision_Mod,      ONLY: fp, f4
  USE PhysConstants,      ONLY: AIRMW, AVO, RSTARG
  USE CMN_Size_Mod,       ONLY: NDUST, NAER
  USE ErrCode_Mod,        ONLY: GC_SUCCESS, GC_FAILURE
  USE Input_Opt_Mod,      ONLY: OptInput,  Set_Input_Opt
  USE State_Grid_Mod,     ONLY: GrdState,  Init_State_Grid
  USE State_Met_Mod,      ONLY: MetState,  Init_State_Met
  USE State_Chm_Mod,      ONLY: ChmState,  Init_State_Chm, Ind_
  USE State_Diag_Mod,     ONLY: DgnState
  USE TaggedDiagList_Mod, ONLY: TaggedDgnList

  IMPLICIT NONE
  PUBLIC

  ! Host state objects (single box I=J=L=1)
  TYPE(OptInput) :: Input_Opt
  TYPE(ChmState) :: State_Chm
  TYPE(MetState) :: State_Met
  TYPE(GrdState) :: State_Grid
  TYPE(DgnState) :: State_Diag   ! minimal body: never Init'd (no live derefs)

  ! Timeline canonical slots consumed by host_fill_tick — a name-resolved
  ! mirror of kpp_box_driver.F90 :193-229 (same byte-gated header order;
  ! array groups carry a base slot + 1-based element offset).
  INTEGER, PARAMETER :: T_SUNCOS=2,  T_TEMP=4,    T_NUMDEN=5,  T_STRATBOX=8
  INTEGER, PARAMETER :: T_ACLAREA=9, T_ACLRADI=10, T_AICE=12,  T_ALIQ=13
  INTEGER, PARAMETER :: T_CLDFR=25,  T_GAMMA_HO2=36
  INTEGER, PARAMETER :: T_OMOC_POA=73, T_OMOC_OPOA=74
  INTEGER, PARAMETER :: T_XAREA=85    ! xArea(1:14) base
  INTEGER, PARAMETER :: T_XH2O=99     ! xH2O(1:14)  base
  INTEGER, PARAMETER :: T_XRADI=113   ! xRadi(1:14) base
  INTEGER, PARAMETER :: T_KHETI_SLA=56  ! KHETI_SLA_1..11 base (slots 56-66)

  ! Aerosol bin count: NDUST(7) + NAER(7) = State_Chm%nAeroType as
  ! allocated by Init_State_Chm under ITS_A_FULLCHEM_SIM — also the
  ! timeline xArea/xRadi/xH2O/xVol group width.
  INTEGER, PARAMETER :: NAERO_BIN = NDUST + NAER

  ! KPP species index -> species-database ModelId (Species/SpcData index),
  ! built once in host_state_init via the real Ind_ lookup.
  INTEGER, PRIVATE :: dbid(NSPEC) = 0
  LOGICAL, PRIVATE :: glue_initialized = .FALSE.

CONTAINS

!-----------------------------------------------------------------------------
!  host_state_init — one-time host construction.
!-----------------------------------------------------------------------------
  SUBROUTINE host_state_init( species_db_path )

    ! Argument is the STAGED family species_database.yml (build_phase1/
    ! copy; passed explicitly by the caller — the pytest test passes the
    ! staged path, Task 4's driver passes its own staging path).
    CHARACTER(LEN=*), INTENT(IN) :: species_db_path

    TYPE(TaggedDgnList) :: tdl
    INTEGER             :: RC, K

    RC = GC_SUCCESS

    !------------------------------------------------------------------
    ! 1. Input options: classic defaults pass, then the explicit switch
    !    table.  Set_Input_Opt is the 14.8.0 defaults init (there is no
    !    routine named InitInputOptions in 14.8.0 — disclosed judgment
    !    call): it allocates AdvectSpc_Name(Max_AdvectSpc) and defaults
    !    DryRun=.FALSE., TurnOffHetRates=.FALSE., LCONV/LWETD/LPSCCHEM=
    !    .FALSE., LMETALCATSO2=.FALSE., ITS_A_FULLCHEM_SIM=.FALSE.,
    !    GAMMA_HO2=0.0.
    !------------------------------------------------------------------
    CALL Set_Input_Opt( am_I_Root = .TRUE., Input_Opt = Input_Opt, RC = RC )
    IF ( RC /= GC_SUCCESS ) THEN
       PRINT *, 'host_state_init: Set_Input_Opt failed, RC=', RC
       STOP 1
    ENDIF

    ! Explicit switch table (plan fact table; LMETALCATSO2 and
    ! ITS_A_FULLCHEM_SIM flip the Set_Input_Opt defaults, the other five
    ! re-pin the same values so no default flip can open a hidden path —
    ! review-focus 4).
    Input_Opt%ITS_A_FULLCHEM_SIM = .TRUE.   ! registry allocates the fullchem
                                            ! aerosol block (AeroArea, ...)
    Input_Opt%LCONV              = .FALSE.  ! no convection in the box
    Input_Opt%LMETALCATSO2       = .TRUE.   ! Julia scenario carries MnII/FeIII
    Input_Opt%LPSCCHEM           = .FALSE.  ! no PSC chemistry (marine BL)
    Input_Opt%LWETD              = .FALSE.  ! no wet deposition
    Input_Opt%TurnOffHetRates    = .FALSE.  ! het rows live
    ! GAMMA_HO2 (7th switch) is per-tick from the timeline gamma_HO2
    ! column — filled in host_fill_tick below.

    ! KPP-driven sulfate paths (b''): both gates FALSE so
    ! Set_Sulfur_Chem_Rates takes the ConvertAlkToEquiv + SulfurAqChem +
    ! SulfurCldChem(->SET_SO2) branches inside the KPP box.
    State_Chm%Do_SulfateMod_SeaSalt = .FALSE.
    State_Chm%Do_SulfateMod_Cld     = .FALSE.

    ! Species database location for the real qfyaml reader inside
    ! Init_Species_Database.
    Input_Opt%SpcDatabaseFile = TRIM( species_db_path )

    !------------------------------------------------------------------
    ! 2. Advected set = the KPP species PLUS 12 chain-only database
    !    species (ruling B, 2026-11-03): DSTbin1-7, NH3, NH4, pFe, SALA,
    !    SALC.  The Fortran het chain resolves its id_* DB ModelIds
    !    (SetStateHet needs DSTbin1-7/pFe/SALA/SALC) and SET_SO2 reads
    !    Spc(id_SO4s)/Spc(id_HMS)/Spc(id_NH4)/Spc(id_NH3) UNGUARDED —
    !    unregistered ids stay -1 and the first Spc(-1) read segfaults.
    !    These 12 are never KPP species, so they never touch the ODE
    !    state; registering them only widens SpcData/SpcDictLocal.
    !    Required before Init_State_Chm: Init_Species_Database counts
    !    Is_Advected via ANY(AdvectSpc_Name == name), and
    !    Init_Mapping_Vectors errors 'No advected species specified!'
    !    when nAdvect == 0.
    !------------------------------------------------------------------
    Input_Opt%N_ADVECT = NSPEC + 12
    DO K = 1, NSPEC
       Input_Opt%AdvectSpc_Name(K) = TRIM( SPC_NAMES(K) )
    ENDDO
    Input_Opt%AdvectSpc_Name(NSPEC+1:NSPEC+12) =                          &
       (/ 'DSTbin1', 'DSTbin2', 'DSTbin3', 'DSTbin4', 'DSTbin5',          &
          'DSTbin6', 'DSTbin7', 'NH3    ', 'NH4    ', 'pFe    ',          &
          'SALA   ', 'SALC   ' /)

    !------------------------------------------------------------------
    ! 3. Grid: minimal single-box body.  Init_State_Grid zeroes/registers
    !    the metadata (no allocations); the 1x1x1 dims are set after so
    !    every later field allocation sees NX=NY=NZ=1.
    !------------------------------------------------------------------
    CALL Init_State_Grid( Input_Opt = Input_Opt,                       &
                          State_Grid = State_Grid, RC = RC              )
    IF ( RC /= GC_SUCCESS ) THEN
       PRINT *, 'host_state_init: Init_State_Grid failed, RC=', RC
       STOP 1
    ENDIF
    State_Grid%NX       = 1
    State_Grid%NY       = 1
    State_Grid%NZ       = 1
    State_Grid%GlobalNX = 1
    State_Grid%GlobalNY = 1
    State_Grid%NestedGrid = .FALSE.

    !------------------------------------------------------------------
    ! 4. Met + Chm via the REAL allocators (not hand-rolled): Init_State_Met
    !    allocates every MetState field the entry chain reads; Init_State_Chm
    !    reads the species database through species_database_mod (qfyaml),
    !    allocates Species(N)%Conc(NX,NY,NZ) zeroed, the registry aerosol
    !    block (AeroArea/AeroRadi/WetAeroArea/AeroH2O 14 bins, ACLArea/
    !    ACLRadi, SSAlk 2, KHETI_SLA 11, OM/OPOA, STATE_PSC, the Ate*/Fe/Mn
    !    families; pHCloud default 5.6), sets nAeroType=NDUST+NAER=14, and —
    !    critically — populates state_chm_mod's PRIVATE SpcDictLocal, the
    !    only writer, so the real Ind_() lookup works afterwards.
    !    TaggedDgnList has no default-null head -> nullify before passing.
    !------------------------------------------------------------------
    CALL Init_State_Met( Input_Opt = Input_Opt, State_Grid = State_Grid, &
                         State_Met = State_Met, RC = RC                  )
    IF ( RC /= GC_SUCCESS ) THEN
       PRINT *, 'host_state_init: Init_State_Met failed, RC=', RC
       STOP 1
    ENDIF

    tdl%head => NULL()
    CALL Init_State_Chm( Input_Opt       = Input_Opt,                   &
                         State_Chm       = State_Chm,                   &
                         State_Grid      = State_Grid,                  &
                         TaggedDiag_List = tdl,       RC = RC           )
    IF ( RC /= GC_SUCCESS ) THEN
       PRINT *, 'host_state_init: Init_State_Chm failed, RC=', RC
       STOP 1
    ENDIF

    !------------------------------------------------------------------
    ! 5. KPP -> database index map, via the real Ind_.  Loud abort on any
    !    miss: every KPP species must exist in the family
    !    species_database.yml or the chain's own Ind_-based lookups would
    !    silently zero rows.
    !------------------------------------------------------------------
    DO K = 1, NSPEC
       dbid(K) = Ind_( TRIM( SPC_NAMES(K) ) )
       IF ( dbid(K) <= 0 ) THEN
          PRINT *, 'host_state_init: KPP species missing from the '//    &
                   'species database: ', TRIM( SPC_NAMES(K) )
          STOP 1
       ENDIF
    ENDDO

    !------------------------------------------------------------------
    ! 6. Classic fullchem_mod.F90:3726-3734 parity (ruling C, 2026-11-03):
    !    push the species-DB Henry constants into the gckpp arrays.  The
    !    chain's CALC_KH hard-fails (RC=-999) on K0=0 — there is NO
    !    fallback in the Fortran — so the gckpp zero default would abort
    !    SetStateHet at its first CALC_KH call.
    !------------------------------------------------------------------
    DO K = 1, NSPEC
       HENRY_K0(K) = State_Chm%SpcData(dbid(K))%Info%Henry_K0
       HENRY_CR(K) = State_Chm%SpcData(dbid(K))%Info%Henry_CR
    ENDDO

    glue_initialized = .TRUE.
    PRINT '(A,I0,A,I0,A)',                                              &
         'host_state_init: host state ready (', State_Chm%nSpecies,      &
         ' db species, nAeroType=', State_Chm%nAeroType, ')'

  END SUBROUTINE host_state_init

!-----------------------------------------------------------------------------
!  host_fill_tick — per-tick refresh of the host state from the timeline
!  row tl(:) and the KPP species vector temp_c(:).
!-----------------------------------------------------------------------------
  SUBROUTINE host_fill_tick( tl, temp_c )

    REAL(dp), INTENT(IN) :: tl(:)      ! timeline row, canonical T_* slots
    REAL(dp), INTENT(IN) :: temp_c(:)  ! KPP C(1:NSPEC) [molec/cm3]

    INTEGER  :: K, N
    REAL(fp) :: numden, airden

    IF ( .NOT. glue_initialized ) THEN
       PRINT *, 'host_fill_tick: host_state_init has not been called'
       STOP 1
    ENDIF

    !------------------------------------------------------------------
    ! State_Met — the 16 fields the entry chain reads, with per-field
    ! provenance (review-focus 3).
    !------------------------------------------------------------------
    ! AIRNUMDEN straight from the scenario timeline (numden column;
    ! molec/cm3 — matches gckpp box units).
    numden = REAL( tl(T_NUMDEN), KIND=fp )

    ! AIRDEN [kg/m3] = AIRNUMDEN * 1e3 * AIRMW / AVO — dry-air density by
    ! ideal gas on the same numden.  SET_SO2 applies its own CNVFAC =
    ! 1e3*AIRMW/(AIRDEN*AVO) (:1024) to convert the molec/cm3 species
    ! concentrations to v/v where it needs them; deriving AIRDEN from the
    ! same numden makes that conversion exactly C/AIRNUMDEN (to fp
    ! rounding).
    airden = numden * 1.0e3_fp * AIRMW / AVO

    State_Met%AIRNUMDEN(1,1,1) = numden
    State_Met%T(1,1,1)         = REAL( tl(T_TEMP),    KIND=fp )  ! temp col
    State_Met%SUNCOS(1,1)      = REAL( tl(T_SUNCOS),  KIND=fp )  ! suncos col
    State_Met%CLDF(1,1,1)      = REAL( tl(T_CLDFR),   KIND=fp )  ! cldFr col
    State_Met%InStratosphere(1,1,1) = ( tl(T_STRATBOX) /= 0.0_dp ) ! stratBox
    State_Met%QI(1,1,1)        = REAL( tl(T_AICE),    KIND=fp )  ! aIce col
    State_Met%QL(1,1,1)        = REAL( tl(T_ALIQ),    KIND=fp )  ! aLiq col
    State_Met%FRLAND(1,1)      = 0.0_fp    ! constructed: marine sea-salt box
    State_Met%FROCEAN(1,1)     = 1.0_fp    ! constructed: 100 % ocean
    State_Met%U(1,1,1)         = 0.0_fp    ! constructed: no advection
    State_Met%V(1,1,1)         = 0.0_fp    ! constructed: no advection
    State_Met%OMEGA(1,1,1)     = 0.0_fp    ! constructed: no updraft
    State_Met%AIRDEN(1,1,1)    = airden    ! derived (see above)
    ! PMID_DRY [hPa] = AIRDEN*RSTARG*T/(AIRMW*1e-3) / 100 — dry partial
    ! pressure by ideal gas on the constructed AIRDEN; the entry code
    ! divides by ATM*1e-2 to get atm (SET_SO2 PATM).
    State_Met%PMID_DRY(1,1,1)  = airden * RSTARG * State_Met%T(1,1,1)   &
                                            * 10.0_fp / AIRMW
    State_Met%AD(1,1,1)        = airden    ! kg dry air in the 1 m3 box:
                                           ! entries use only AD/AIRVOL
    State_Met%AIRVOL(1,1,1)    = 1.0_fp    ! [m3] box volume

    !------------------------------------------------------------------
    ! State_Chm — aerosol / composition inputs from the timeline columns.
    !------------------------------------------------------------------
    DO N = 1, NAERO_BIN
       ! Aerosol surface/radius/water per bin <- xArea/xRadi/xH2O columns
       ! (scenario export, cm2/cm3 / cm / cm3/cm3).
       State_Chm%AeroArea   (1,1,1,N) = REAL( tl(T_XAREA+N-1), KIND=fp )
       State_Chm%AeroRadi   (1,1,1,N) = REAL( tl(T_XRADI+N-1), KIND=fp )
       State_Chm%AeroH2O    (1,1,1,N) = REAL( tl(T_XH2O +N-1), KIND=fp )
       ! WetAeroArea: the Julia scenario carries ONE per-bin surface; the
       ! wet/dry distinction the full model draws does not exist in the
       ! box, so both read xArea (SulfurAqChem's K_MT reads WetAeroArea
       ! bins 11/12 = SALA/SALC).
       State_Chm%WetAeroArea(1,1,1,N) = REAL( tl(T_XAREA+N-1), KIND=fp )
    ENDDO

    State_Chm%ACLArea(1,1,1) = REAL( tl(T_ACLAREA), KIND=fp )  ! aClArea col
    State_Chm%ACLRadi(1,1,1) = REAL( tl(T_ACLRADI), KIND=fp )  ! aClRadi col
    State_Chm%OMOC_POA (1,1) = REAL( tl(T_OMOC_POA), KIND=fp ) ! OMOC_POA col
    State_Chm%OMOC_OPOA(1,1) = REAL( tl(T_OMOC_OPOA), KIND=fp )! OMOC_OPOA col

    ! KHETI_SLA (Task-4 handoff item 1, preferred home): classic computes
    ! these 11 PSC-uptake probabilities in GeosCore/ucx_mod.F90, outside the
    ! vendored closure; fullChem_SetStateHet only COPIES State_Chm%KHETI_SLA
    ! into State_Het (:811).  Fill from the timeline KHETI_SLA_1..11 columns
    ! so the copy sees them — the same 11 values the pre-Task-4 driver wrote
    ! straight into State_Het.
    DO N = 1, 11
       State_Chm%KHETI_SLA(1,1,1,N) = REAL( tl(T_KHETI_SLA+N-1), KIND=fp )
    ENDDO

    ! Chain-owned outputs, zeroed defensively pre-chain (SET_SO2 writes
    ! isCloud/pHCloud/HPlusCloud/HSO3_aq/SO3_aq/FeIII_A/MnII_A/...;
    ! SetStateHet rewrites FeIII_A/MnII_A/AMAX):
    State_Chm%isCloud  (1,1,1)   = 0.0_fp
    State_Chm%FeIII_A  (1,1,1)   = 0.0_fp
    State_Chm%MnII_A   (1,1,1)   = 0.0_fp
    State_Chm%FeIII_AMAX(1,1,1)  = 0.0_fp
    State_Chm%MnII_AMAX(1,1,1)   = 0.0_fp
    State_Chm%SSAlk    (1,1,1,1:2) = 0.0_fp   ! pointed but never read live
                                              ! in 14.8.0 SET_SO2
    State_Chm%STATE_PSC(1,1,1)   = 0.0_f4    ! REAL(f4) member; no PSC in a
                                             ! marine BL box

    !------------------------------------------------------------------
    ! Per-tick Input_Opt: the 7th switch (gamma_HO2 <- timeline column).
    !------------------------------------------------------------------
    Input_Opt%GAMMA_HO2 = REAL( tl(T_GAMMA_HO2), KIND=fp )

    !------------------------------------------------------------------
    ! Species concentrations — MOLEC/CM3 IDENTITY (T3 review ruling
    ! 2026-11-03, remedy A): classic runs the chemistry block with
    ! Species%Conc in molec/cm3 (Convert_Spc_Units converts in place,
    ! fullchem_mod.F90 :429/:898/:944); SET_SO2 multiplies Conc by its own
    ! CNVFAC (:1024-:1025) and divides K_CLD(6) by raw Conc (:1394).  The
    ! v/v reading (the :508 CVF) belongs to fullchem_HetDropChem — a path
    ! the box never calls.
    !     Species(dbid(k))%Conc(1,1,1) = temp_c(k)
    ! dp and fp are both 8-byte under -DUSE_REAL8 (ruling A), so the
    ! assignment is exact; the dump test's 1e-6 gate stays as a
    ! conservative upper bound.
    !------------------------------------------------------------------
    DO K = 1, NSPEC
       State_Chm%Species(dbid(K))%Conc(1,1,1) = temp_c(K)
    ENDDO

  END SUBROUTINE host_fill_tick

END MODULE kpp_box_host_glue
