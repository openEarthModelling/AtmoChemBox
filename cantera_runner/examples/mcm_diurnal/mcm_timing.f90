module mcm_timing
  use iso_fortran_env, only: int64
  use mcm_isoprene_Precision, only: dp
  implicit none
  private
  public :: next_checkpoint, configure_checkpoints, record_checkpoint, write_checkpoints

  real(dp), protected :: next_checkpoint = huge(0._dp)
  integer, allocatable :: targets(:), indices(:), work_counts(:,:)
  integer :: cursor = 1
  integer(int64), allocatable :: marks(:)
  real(dp), allocatable :: states(:,:)

contains

  subroutine configure_checkpoints(times, monitors)
    integer, intent(in) :: times(:), monitors(:)
    targets = times
    indices = monitors
    allocate(marks(size(times)), work_counts(3, size(times)), states(size(monitors), size(times)))
    next_checkpoint = real(targets(cursor), dp)
  end subroutine configure_checkpoints

  subroutine record_checkpoint(state, counters)
    real(dp), intent(in) :: state(:)
    integer, intent(in) :: counters(:)
    call system_clock(marks(cursor))
    work_counts(:, cursor) = counters(1:3)
    states(:, cursor) = state(indices)
    cursor = cursor + 1
    next_checkpoint = huge(0._dp)
    if (cursor <= size(targets)) next_checkpoint = real(targets(cursor), dp)
  end subroutine record_checkpoint

  subroutine write_checkpoints(directory, origin, finished, clock_rate, ppbv, names)
    character(*), intent(in) :: directory, names(:)
    integer(int64), intent(in) :: origin, finished, clock_rate
    real(dp), intent(in) :: ppbv
    integer :: unit, i, j
    if (cursor /= size(targets) + 1) error stop 'missing KPP timing checkpoint'
    marks(size(targets)) = finished
    open(newunit=unit, file=directory // '/checkpoints.csv', status='replace')
    write(unit, '(A)') 'time_s,integration_s,rhs_calls,jacobian_calls,steps'
    do i = 1, size(targets)
      write(unit, '(I0,",",ES26.17E3,3(",",I0))') targets(i), &
           real(marks(i)-origin, dp) / real(clock_rate, dp), work_counts(:, i)
    end do
    close(unit)

    open(newunit=unit, file=directory // '/checkpoint_states.csv', status='replace')
    write(unit, '(A)', advance='no') 'time_s'
    do j = 1, size(indices)
      write(unit, '(",",A)', advance='no') trim(names(indices(j)))
    end do
    write(unit, '()')
    do i = 1, size(targets)
      write(unit, '(I0)', advance='no') targets(i)
      do j = 1, size(indices)
        write(unit, '(",",ES26.17E3)', advance='no') states(j, i) / ppbv
      end do
      write(unit, '()')
    end do
    close(unit)
  end subroutine write_checkpoints
end module mcm_timing
