module gckpp_Precision
  integer, parameter :: dp = kind(1.d0), sp = kind(1.e0)
end module

module gckpp_Parameters
  use gckpp_Precision
  integer, parameter :: NSPEC = 1
end module

module gckpp_Global
  use gckpp_Parameters
  implicit none
  real(dp) :: TEMP
  include 'commonIncludeVars.H'
end module

include 'rateLawUtilFuncs.F90'
include 'Hg/Hg_RateLawFuncs.F90'

program hg_reference
  use gckpp_Global, only: dp, TEMP, SR_TEMP, NUMDEN, HetState
  use Hg_RateLawFuncs, only: CloudHet_Hg, Het_HgIIP_Org, Het_HgIIP_Inorg
  implicit none
  type(HetState) :: H
  logical :: troposphere
  integer :: status
  real(dp) :: f, gamma, srMw, capture

  do
    read(*,*,iostat=status) TEMP, NUMDEN, troposphere, f, H%aLiq, H%rLiq, H%aIce, &
                           H%fracOrgAer, gamma, srMw
    if (is_iostat_end(status)) exit
    if (status /= 0) error stop "invalid Hg fixture"
    SR_TEMP = sqrt(TEMP)
    H%cloudBox = troposphere .or. TEMP >= 258.0_dp .or. f >= 1.e-3_dp
    H%CldFr = min(max(f, 0.0_dp), 1.0_dp)
    H%ClearFr = 1.0_dp - H%CldFr
    H%fracInorgAer = 1.0_dp - H%fracOrgAer
    capture = 0.0_dp
    if (H%cloudBox) capture = CloudHet_Hg(H, srMw, gamma)
    write(*,'(3ES26.17E3)') capture, Het_HgIIP_Org(H, gamma, srMw), Het_HgIIP_Inorg(H, gamma, srMw)
  end do
end program
