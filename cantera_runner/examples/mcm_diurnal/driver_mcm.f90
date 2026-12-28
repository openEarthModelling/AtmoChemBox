program KPP_ROOT_Driver
  use iso_fortran_env, only: int64
  use ieee_arithmetic, only: ieee_is_finite
  use KPP_ROOT_Model
  use KPP_ROOT_Initialize, only: Initialize
  use mcm_timing, only: configure_checkpoints, write_checkpoints
  use constants_mcm, only: M, O2, H2O, zenith, J, set_mcm_photolysis, &
       define_constants_mcm, forcing_cosines, forcing_start, forcing_step
  implicit none

  integer :: input, output, i, n, start_s, end_s, step_s, output_s, tick, next_s
  integer :: listed_tick, num_monitors, error_code, counters(20), totals(20), controls(20)
  integer, allocatable :: monitors(:), checkpoints(:)
  integer(int64) :: begin_tick, end_tick, clock_rate, solve_ticks, start_clock, initialized
  real(dp) :: rtol_input, atol_ppbv, ppbv, oxygen_fraction, water_fraction, value, status(20)
  real(dp) :: rhs(NVAR), flux(NREACT), fixed(NFIX)
  real(dp) :: real_controls(20)
  character(4096) :: settings, output_path
  character(32) :: species

  call system_clock(start_clock, clock_rate)
  call get_command_argument(1, settings)
  call get_command_argument(2, output_path)
  open(newunit=input, file=trim(settings), status='old', action='read')
  read(input, *) TEMP, M, water_fraction, oxygen_fraction, rtol_input, atol_ppbv
  read(input, *) start_s, end_s, step_s, output_s
  ppbv = M * 1e-9_dp
  H2O = water_fraction * M
  O2 = oxygen_fraction * M
  call define_constants_mcm()
  ATOL = atol_ppbv * ppbv
  RTOL = rtol_input
  call Initialize()
  read(input, *) n
  do i = 1, n
    read(input, *) species, value
    C(species_index(species)) = value * ppbv
  end do
  read(input, *) num_monitors
  allocate(monitors(num_monitors))
  do i = 1, num_monitors
    read(input, *) species
    monitors(i) = species_index(species)
  end do

  if (start_s == end_s) then
    read(input, *) listed_tick, zenith
    call set_mcm_photolysis()
    fixed = 0._dp
    call Update_RCONST(C(1:NVAR))
    call Fun(C(1:NVAR), fixed, RCONST, rhs, flux)
    open(newunit=output, file=trim(output_path) // '/rates.csv', status='replace')
    write(output, '(A)') 'reaction,flux_cgs'
    do i = 1, NREACT
      write(output, '(A,",",ES26.17E3)') trim(EQN_TAGS(i)), flux(i)
    end do
    close(output)
    open(newunit=output, file=trim(output_path) // '/rhs.csv', status='replace')
    write(output, '(A)') 'species,rhs_cgs'
    do i = 1, NVAR
      write(output, '(A,",",ES26.17E3)') trim(SPC_NAMES(i)), rhs(i)
    end do
    close(output)
    open(newunit=output, file=trim(output_path) // '/photolysis.csv', status='replace')
    write(output, '(A)') 'slot,j_s1'
    do i = 1, size(J)
      write(output, '(I0,",",ES26.17E3)') i, J(i)
    end do
    close(output)
    stop
  end if

  controls = 0
  real_controls = 0._dp
  ! ICNTRL(1)=0 enables the nonautonomous RHS with interpolated solar forcing.
  controls(3) = 4 ! RODAS-3.
  controls(4) = 100000
  controls(15) = 1 ! Refresh state-dependent rate constants inside the integrator.
  totals = 0
  solve_ticks = 0_int64
  forcing_start = real(start_s, dp)
  forcing_step = real(step_s, dp)
  allocate(forcing_cosines((end_s - start_s) / step_s + 1))
  do i = 1, size(forcing_cosines)
    read(input, *) listed_tick, value
    if (listed_tick /= start_s + step_s * (i - 1)) error stop 'photolysis grid mismatch'
    forcing_cosines(i) = cos(value)
  end do
  if (output_s == 0) then
    read(input, *) n, real_controls(2)
    if (n < 1 .or. real_controls(2) <= 0._dp) error stop 'invalid continuous run controls'
    allocate(checkpoints(n))
    do i = 1, n
      read(input, *) checkpoints(i)
    end do
    if (checkpoints(1) <= start_s .or. checkpoints(n) /= end_s) error stop 'invalid checkpoint endpoints'
    if (any(checkpoints(2:n) <= checkpoints(1:n-1))) error stop 'unordered checkpoints'
    call configure_checkpoints(checkpoints, monitors)
    controls(4) = 1000000
    call system_clock(initialized)
    call integrate_interval(start_s, end_s)
    call open_states()
    call write_state(end_s)
    close(output)
    call write_checkpoints(trim(output_path), begin_tick, end_tick, clock_rate, ppbv, SPC_NAMES)
  else
    call system_clock(initialized)
    call open_states()
    call write_state(start_s)
    do tick = start_s, end_s - 1, output_s
      next_s = min(tick + output_s, end_s)
      call integrate_interval(tick, next_s)
      if (mod(next_s, output_s) == 0 .or. next_s == end_s) call write_state(next_s)
    end do
    close(output)
  end if
  close(input)
  open(newunit=output, file=trim(output_path) // '/solver.csv', status='replace')
  write(output, '(A)') 'initialization_s,integration_s,rhs_calls,jacobian_calls,steps'
  write(output, '(2(ES26.17E3,","),I0,2(",",I0))') &
       real(initialized - start_clock, dp) / real(clock_rate, dp), &
       real(solve_ticks, dp) / real(clock_rate, dp), totals(1:3)
  close(output)

contains

  subroutine integrate_interval(first, last)
    integer, intent(in) :: first, last
    call system_clock(begin_tick)
    call Integrate(real(first, dp), real(last, dp), ICNTRL_U=controls, RCNTRL_U=real_controls, &
                   ISTATUS_U=counters, RSTATUS_U=status, IERR_U=error_code)
    call system_clock(end_tick)
    solve_ticks = solve_ticks + end_tick - begin_tick
    if (error_code < 0 .or. abs(status(1) - real(last, dp)) > 1e-8_dp) error stop 'RODAS-3 failed'
    totals = totals + counters
    if (.not. all(ieee_is_finite(C(1:NVAR)))) error stop 'non-finite concentration'
  end subroutine integrate_interval

  subroutine open_states()
    integer :: j
    open(newunit=output, file=trim(output_path) // '/states.csv', status='replace')
    write(output, '(A)', advance='no') 'time_s'
    do j = 1, num_monitors
      write(output, '(",",A)', advance='no') trim(SPC_NAMES(monitors(j)))
    end do
    write(output, '()')
  end subroutine open_states

  integer function species_index(name) result(index)
    character(*), intent(in) :: name
    do index = 1, NSPEC
      if (trim(SPC_NAMES(index)) == name) return
    end do
    write(*, *) 'Unknown species ', trim(name)
    error stop
  end function species_index

  subroutine write_state(seconds)
    integer, intent(in) :: seconds
    integer :: j
    write(output, '(I0)', advance='no') seconds
    do j = 1, num_monitors
      write(output, '(",",ES26.17E3)', advance='no') C(monitors(j)) / ppbv
    end do
    write(output, '()')
  end subroutine write_state
end program KPP_ROOT_Driver
