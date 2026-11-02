!------------------------------------------------------------------------------
! host_link_stubs.F90 — link stubs for host-closure externals (phase-2 Task 2)
!
! The vendored host closure (origin_mechanisms/geoschem_14.8.0_host/, linked
! into kpp_box_driver.exe by the Makefile HOSTOBJ group) references exactly
! ONE symbol defined outside the vendored tree: GeosUtil/error_mod.F90's
! classic GEOS_CHEM_STOP branch ends with
!
!     CALL CLEANUP( SHADOW_am_I_Root, SHADOW_Input_Opt, .TRUE., RC )
!     CALL EXIT( 99999 )
!
! Upstream's CLEANUP is GeosCore/cleanup.F90 — a GeosCore file outside the
! USE-closure (the call is an implicit external CALL, invisible to the
! extraction BFS) that would drag in the whole model shutdown chain
! (carbon/mercury/seasalt/sulfate/transport/history cleanup, ...), none of
! which is vendored or wanted.  GEOS_CHEM_STOP sits on the fatal-error path
! only and hard-exits right after the call, so the box links this no-op
! instead: the process terminates via EXIT(99999) either way, and normal
! box execution (gas mode now, het mode from Task 4) never reaches it.
!
! The dummy list matches the error_mod call site (am_I_Root, Input_Opt,
! CleanCC, RC) — the only caller in the closure.  NB upstream 14.8.0
! GeosCore/cleanup.F90 itself declares a different list (Input_Opt,
! State_Grid, ERROR, RC); the mismatch is upstream's latent quirk on this
! never-taken path, irrelevant to a no-op.
!------------------------------------------------------------------------------
SUBROUTINE CLEANUP( am_I_Root, Input_Opt, CleanCC, RC )

  USE ErrCode_Mod,   ONLY : GC_SUCCESS
  USE Input_Opt_Mod, ONLY : OptInput

  IMPLICIT NONE

  LOGICAL,          INTENT(IN)  :: am_I_Root   ! Root CPU? (unused)
  TYPE(OptInput),   POINTER     :: Input_Opt   ! Input options (unused)
  LOGICAL,          INTENT(IN)  :: CleanCC     ! Clean carbon? (unused)
  INTEGER,          INTENT(OUT) :: RC          ! Success/failure

  ! No-op: the caller (GEOS_CHEM_STOP) hard-exits immediately after this
  ! call; there is nothing to deallocate for the box (fatal path only).
  RC = GC_SUCCESS

END SUBROUTINE CLEANUP
