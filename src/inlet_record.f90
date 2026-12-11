module mod_inlet_record
  use, intrinsic :: iso_fortran_env, only: real32,int64,error_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mpi
  use mod_types, only: rp,dp
  use mod_param, only: ng,l,dl,nh_v,nh_p,x0,unset_x0,ix0,save_freq,is_timing
  use mod_plan, only: write_plan_file_mpi
  implicit none
  private
  public :: record_init,record_step,record_finalize

  integer :: comm_record = MPI_COMM_NULL, writer_rank, ny, nz, lo_y, lo_z
  integer :: samples = 0, block_size
  integer, allocatable :: local_ix(:)
  integer :: first_global_x
  ! Only one timestep on the device. Accumulate in file order on the host.
  real(real32), allocatable :: snapshot(:,:,:,:), history(:,:,:,:,:)

contains

  subroutine record_init(lo,hi,istep)
    integer, intent(in) :: lo(3),hi(3),istep
    integer :: myid,ierr,i,nlocal,istat,color
    integer, allocatable :: planes(:)
    real(dp), allocatable :: positions(:)
    logical, allocatable :: owned(:)
    real(dp) :: dx

    call MPI_COMM_RANK(MPI_COMM_WORLD,myid,ierr)
    if(save_freq <= 0) call invalid('save_freq must be positive')
    positions = pack(x0,x0 /= unset_x0)
    dx = real(dl(1),dp)
    if(size(positions) == 0) then
      if(ix0 < 1 .or. ix0 > ng(1)) call invalid('give x0 in &save_plans (or a valid legacy ix0)')
      planes = [ix0]
      positions = [real(ix0,dp)*dx]
    else
      if(ix0 /= 0) call invalid('give either x0 or the legacy ix0')
      if(any(.not.ieee_is_finite(positions))) call invalid('x0 must be finite')
      if(any(positions < 0._dp) .or. any(positions > real(l(1),dp))) call invalid('x0 must lie in [0,Lx]')
      planes = max(1,min(ng(1),nint(positions/dx)))
    end if
    do i=1,size(planes)
      if(any(planes(:i-1) == planes(i))) call invalid('two x0 positions select the same grid plane')
    end do
    if(myid == 0) then
      do i=1,size(planes)
        write(*,'(a,es16.8,a,i0,a,es16.8)') 'Inlet record x0=',positions(i), &
          ' -> ix0=',planes(i),', x(u)=',real(planes(i),dp)*dx
      end do
    end if

    ! Ranks sharing an X slab own the same list of planes and can reuse
    ! one communicator for all of them. Different slabs write separate files.
    owned = planes >= lo(1) .and. planes <= hi(1)
    nlocal = count(owned)
    color = merge(lo(1),MPI_UNDEFINED,nlocal > 0)
    call MPI_COMM_SPLIT(MPI_COMM_WORLD,color,myid,comm_record,ierr)
    if(ierr /= MPI_SUCCESS) call invalid('could not create plan communicator')
    if(nlocal == 0) return
    call MPI_COMM_RANK(comm_record,writer_rank,ierr)
    first_global_x = lo(1)
    local_ix = pack(planes,owned)-first_global_x+1
    ny = hi(2)-lo(2)+1
    nz = hi(3)-lo(3)+1
    lo_y = lo(2)
    lo_z = lo(3)
    if(int(ny,int64)*int(nz,int64)*int(save_freq,int64) > int(huge(1),int64)) &
      call invalid('too many values per rank for MPI-IO; reduce save_freq')
    allocate(snapshot(nz,ny,5,nlocal),stat=istat)
    if(istat /= 0) call invalid('could not allocate the current planes')
    !$acc enter data copyin(local_ix) create(snapshot)

    ! Keep the usual save_freq boundaries after a restart. The first file
    ! contains only the samples collected after loading the checkpoint.
    block_size = save_freq-modulo(istep,save_freq)
    call allocate_history()
  end subroutine record_init

  subroutine record_step(istep,u,v,w,p)
    integer, intent(in) :: istep
    real(rp), intent(in) :: u(1-nh_v:,1-nh_v:,1-nh_v:),v(1-nh_v:,1-nh_v:,1-nh_v:), &
                            w(1-nh_v:,1-nh_v:,1-nh_v:),p(1-nh_p:,1-nh_p:,1-nh_p:)
    integer :: ip,i,j,k,f,global_ix,status
    real(dp) :: elapsed(5)

    if(comm_record == MPI_COMM_NULL) return
    if(.not.allocated(history)) call allocate_history()
    samples = samples+1
    !$acc wait
    !$acc parallel loop collapse(3) default(present) present(u,v,w,p,snapshot,local_ix) private(i) async(1)
    do ip=1,size(local_ix)
      do j=1,ny
        do k=1,nz
          i = local_ix(ip)
          snapshot(k,j,1,ip) = real(u(i  ,j,k),real32)
          snapshot(k,j,2,ip) = real(u(i-1,j,k),real32)
          snapshot(k,j,3,ip) = real(v(i  ,j,k),real32)
          snapshot(k,j,4,ip) = real(w(i  ,j,k),real32)
          snapshot(k,j,5,ip) = real(p(i  ,j,k),real32)
        end do
      end do
    end do
    !$acc update self(snapshot) async(1)
    !$acc wait(1)
    do ip=1,size(local_ix)
      do f=1,5
        do j=1,ny
          history(:,samples,j,f,ip) = snapshot(:,j,f,ip)
        end do
      end do
    end do
    if(samples < block_size) return

    do ip=1,size(local_ix)
      global_ix = local_ix(ip)+first_global_x-1
      if(is_timing) then
        call write_plan_file_mpi(comm_record,istep,block_size,global_ix,ng(2),ng(3),lo_y,lo_z,ny,nz, &
                                 history(:,:,:,:,ip),status,elapsed)
      else
        call write_plan_file_mpi(comm_record,istep,block_size,global_ix,ng(2),ng(3),lo_y,lo_z,ny,nz, &
                                 history(:,:,:,:,ip),status)
      end if
      if(status /= MPI_SUCCESS) then
        write(error_unit,'(3(a,i0))') 'ERROR inlet recording at ix0=',global_ix,', step=',istep,', status=',status
        call MPI_ABORT(MPI_COMM_WORLD,1,status)
      end if
      if(is_timing .and. writer_rank == 0) then
        write(*,'(a,i0,a,i0,a,4(1x,f12.3))') 'Inlet save at step ',istep,', ix0=',global_ix, &
          ': view/write/close/total max (s):',elapsed(2:5)
      end if
    end do
    samples = 0
    if(block_size /= save_freq) then
      block_size = save_freq
      deallocate(history)
    end if
  end subroutine record_step

  subroutine allocate_history()
    integer :: istat

    allocate(history(nz,block_size,ny,5,size(local_ix)),stat=istat)
    if(istat /= 0) call invalid('could not allocate plan history; reduce save_freq')
  end subroutine allocate_history

  subroutine record_finalize()
    integer :: ierr

    if(comm_record == MPI_COMM_NULL) return
    !$acc exit data delete(snapshot,local_ix)
    deallocate(snapshot,local_ix)
    if(allocated(history)) deallocate(history)
    call MPI_COMM_FREE(comm_record,ierr)
    comm_record = MPI_COMM_NULL
    samples = 0
  end subroutine record_finalize

  subroutine invalid(message)
    character(len=*), intent(in) :: message
    integer :: ierr

    write(error_unit,'(a)') 'ERROR inlet recording: '//message
    call MPI_ABORT(MPI_COMM_WORLD,1,ierr)
  end subroutine invalid

end module mod_inlet_record
