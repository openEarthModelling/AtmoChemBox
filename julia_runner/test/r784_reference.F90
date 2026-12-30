program r784_reference
  use gckpp_Global, only: HetState, SR_MW, SR_TEMP, NUMDEN, RELHUM, TEMP
  use gckpp_Parameters, only: ind_NO2, dp
  use fullchem_RateLawFuncs, only: NO2uptk1stOrdAndCloud
  implicit none
  type(HetState) :: H
  integer :: status

  SR_MW(ind_NO2) = sqrt(46.01_dp)
  do
    read(*,*,iostat=status) TEMP, NUMDEN, RELHUM, H%CldFr, H%ClearFr, &
                           H%aLiq, H%rLiq, H%aIce, H%rIce, H%xArea, H%xRadi
    if (is_iostat_end(status)) exit
    if (status /= 0) error stop "invalid R784 fixture"
    SR_TEMP = sqrt(TEMP)
    write(*,'(ES26.17E3)') NO2uptk1stOrdAndCloud(H)
  end do
end program r784_reference
