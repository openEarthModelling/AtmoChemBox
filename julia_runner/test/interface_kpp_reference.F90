program interface_kpp_reference
  use gckpp_Global
  use gckpp_Parameters
  use gckpp_Rates, only: Update_RCONST
  use gckpp_Function, only: Fun
  use rateLawUtilFuncs, only: Ars_L1k, kIIR1Ltd
  implicit none

  integer, parameter :: fp = dp, i = 1, j = 1, l = 1
  type aerosol
     real(dp) :: WetAeroArea(1,1,1,14), AeroRadi(1,1,1,14)
  end type
  type(aerosol) :: State_Chm
  integer :: status
  logical :: SALAAL_gt_0_1, SALCAL_gt_0_1, O3_gt_1e10
  real(dp) :: k_ex, liquid, p_atm, mn, fe, fc, kp(6), k21, bisulfite, sulfite
  real(dp) :: progress(NREACT), tendency(NVAR)
  namelist /box/ TEMP, NUMDEN, RELHUM, SUNCOS, liquid, p_atm, mn, fe, &
       State_Het, C, SRHOCl, SRHOBr, FOUR_R_T, FOUR_RGASLATM_T, EIGHT_RSTARG_T

  read(*,*) MW
  SR_MW = sqrt(MW)
  HENRY_K0(ind_HOCl) = 650.0_dp
  HENRY_CR(ind_HOCl) = 5900.0_dp
  HENRY_K0(ind_HOBr) = 1300.0_dp
  HENRY_CR(ind_HOBr) = 4000.0_dp
  State_Het%AVO = 6.022140857e23_dp
  State_Het%TurnOffHetRates = .false.
  PHOTOL = 0.0_dp
  SRO3 = 0.0_dp
  DO_FUN = .true.

  do
     read(*,nml=box,iostat=status)
     if (is_iostat_end(status)) exit
     if (status /= 0) error stop "invalid KPP state"
     SR_TEMP = sqrt(TEMP)
     INV_TEMP = 1.0_dp / TEMP
     K300_OVER_TEMP = 300.0_dp / TEMP
     TEMP_OVER_K300 = TEMP / 300.0_dp
     H2O = C(ind_H2O)

     State_Chm%WetAeroArea(1,1,1,:) = State_Het%xArea
     State_Chm%AeroRadi(1,1,1,:) = State_Het%xRadi
     K_MT = 0.0_dp
     include 'sea_salt.inc'

     K_CLD = 0.0_dp
     K_MDL = 0.0_dp
     fc = State_Het%CldFr
     if (fc > 1e-4_dp .and. TEMP > 258.0_dp .and. C(ind_SO2)/NUMDEN > 1e-20_dp &
         .and. liquid > 1e-20_dp .and. State_Het%pHCloud > 0.0_dp) then
        call AQCHEM_SO2(i, j, l, liquid, TEMP, p_atm, C(ind_SO2)/NUMDEN, C(ind_H2O2)/NUMDEN, &
             C(ind_O3)/NUMDEN, C(ind_CH2O)/NUMDEN, 10.0_dp**(-State_Het%pHCloud), mn, fe, &
             kp(1), kp(2), k21, kp(3), bisulfite, sulfite, kp(4), kp(5), kp(6))
        K_CLD = kp * fc
        K_CLD([1,2,4]) = K_CLD([1,2,4]) / NUMDEN
        K_CLD(6) = K_CLD(6) / C(ind_SO2)
        K_MDL = Cloud_CH2O_MDL(C(ind_MDL), C(ind_CH2O), fc, TEMP, liquid)
     end if

     call Update_RCONST()
     RCONST(14:782) = 0.0_dp
     RCONST(891:) = 0.0_dp
     call Fun(C(1:NVAR), C(NVAR+1:), RCONST, tendency, progress)
     if (any(progress(14:782) /= 0.0_dp) .or. any(progress(891:) /= 0.0_dp)) error stop "gas contamination"
     write(*,'(*(ES26.17E3,1X))') progress(1:13), progress(783:890), tendency
  end do
contains
  include 'aqueous.inc'
end program
