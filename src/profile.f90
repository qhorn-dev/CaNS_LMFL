! Optional synchronized wall-clock profiling, usable with HIP/OpenACC and CPU builds.
module mod_profile
  use mpi
  use, intrinsic :: iso_fortran_env, only: real64,output_unit
  implicit none
  private
  integer, parameter, public :: prof_step=1,prof_momentum=2,prof_diffusion=3, &
    prof_boundary_rhs=4,prof_poisson=5,prof_projection=6,prof_output=7, &
    prof_fft=8,prof_transpose=9,prof_tridiagonal=10,prof_scalars=11
  integer, parameter :: nregions=11
  character(len=24), parameter :: names(nregions) = [character(len=24) :: &
    'step_total','momentum_and_forcing','implicit_velocity','boundary_and_rhs', &
    'poisson_total','projection_and_bc','checks_and_output', &
    'fft_and_processing','transposes','tridiagonal','scalars']
  logical :: enabled=.false.,active=.false.
  integer :: skip=4,seen=0,sampled=0
  integer :: calls(nregions)=0
  real(real64) :: started(nregions)=0._real64,elapsed(nregions)=0._real64
  public :: profile_init,profile_begin_step,profile_end_step,profile_start,profile_stop,profile_print
contains
  subroutine profile_init()
    character(len=32) :: value
    integer :: status,ios,rank,ierr
    enabled=.false.; active=.false.; skip=4; seen=0; sampled=0
    calls=0; started=0._real64; elapsed=0._real64
    call get_environment_variable('CANS_PROFILE',value,status=status)
    if(status /= 0) return
    enabled=trim(value)=='1'
    if(.not.enabled) return
    call get_environment_variable('CANS_PROFILE_SKIP',value,status=status)
    if(status==0) then
      read(value,*,iostat=ios) skip
      if(ios/=0) skip=4
      skip=max(0,skip)
    end if
    call MPI_COMM_RANK(MPI_COMM_WORLD,rank,ierr)
    if(rank==0) write(output_unit,'(a,i0,a)') &
      'PROFILE enabled; skipping first ',skip,' steps; GPU waits perturb overlap.'
  end subroutine

  subroutine profile_begin_step()
    if(.not.enabled) return
    seen=seen+1
    active=seen>skip
    call profile_start(prof_step)
  end subroutine

  subroutine profile_end_step()
    if(.not.active) return
    call profile_stop(prof_step)
    sampled=sampled+1
    active=.false.
  end subroutine

  subroutine profile_start(region)
    integer, intent(in) :: region
    if(.not.active) return
    !$acc wait
    started(region)=MPI_WTIME()
  end subroutine

  subroutine profile_stop(region)
    integer, intent(in) :: region
    if(.not.active) return
    !$acc wait
    elapsed(region)=elapsed(region)+MPI_WTIME()-started(region)
    calls(region)=calls(region)+1
  end subroutine

  subroutine profile_print()
    real(real64) :: sums(nregions),maxima(nregions),mean_calls(nregions),count_sums(nregions)
    integer :: rank,nproc,ierr,i
    if(.not.enabled) return
    call MPI_COMM_RANK(MPI_COMM_WORLD,rank,ierr)
    call MPI_COMM_SIZE(MPI_COMM_WORLD,nproc,ierr)
    call MPI_REDUCE(elapsed,sums,nregions,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
    call MPI_REDUCE(elapsed,maxima,nregions,MPI_DOUBLE_PRECISION,MPI_MAX,0,MPI_COMM_WORLD,ierr)
    mean_calls=real(calls,real64)
    call MPI_REDUCE(mean_calls,count_sums,nregions,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
    if(rank/=0) return
    write(output_unit,'(a,i0,a,i0)') 'PROFILE summary: sampled_steps=',sampled,' ranks=',nproc
    write(output_unit,'(a)') 'PROFILE times in seconds; avg/maxrank are accumulated rank times per sampled step.'
    write(output_unit,'(a)') 'PROFILE detail regions accumulate across callers; parent/child times overlap.'
    write(output_unit,'(a)') 'PROFILE poisson_total contains FFT/transposes/tridiagonal; '// &
      'implicit_velocity also contains tridiagonal.'
    write(output_unit,'(a)') 'PROFILE synchronization changes overlap; compare production speed with CANS_PROFILE unset.'
    if(sampled==0) return
    do i=1,nregions
      if(count_sums(i)<=0._real64) cycle
      write(output_unit,'(3a,3(a,f12.6),a,f10.1)') 'PROFILE ',trim(names(i)),':', &
        ' avg_s/step=',sums(i)/(nproc*real(sampled,real64)), &
        ' maxrank_s/step=',maxima(i)/sampled, &
        ' avg_s/call=',sums(i)/count_sums(i),' calls/rank=',count_sums(i)/nproc
    end do
    flush(output_unit)
  end subroutine
end module mod_profile
