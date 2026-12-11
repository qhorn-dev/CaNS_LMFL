module mod_plan
  use, intrinsic :: iso_fortran_env, only: real32,real64,int32,int64
  use mpi
  implicit none
  private
  public :: make_fname,write_plan_file_mpi


  character(len=8), parameter :: plan_magic = 'CANSINL2'

contains

  subroutine make_fname(start_it, save_freq, ix0, fname)
    integer, intent(in) :: start_it
    integer, intent(in) :: save_freq, ix0
    character(len=*), intent(out) :: fname
    integer :: end_it

    end_it = start_it + save_freq - 1
    write(fname,'("it",I0,"_",I0,"_",I0,".bin")') start_it, end_it, ix0
  end subroutine make_fname

  subroutine write_plan_file_mpi(comm, istep_end, save_freq, ix0, ny_g, nz_g, lo_y, lo_z, ny_l, nz_l, &
                                 fields, iostat_out, timings)
    integer, intent(in) :: comm
    integer, intent(in) :: istep_end
    integer, intent(in) :: save_freq, ix0, ny_g, nz_g, lo_y, lo_z, ny_l, nz_l
    ! The recorder accumulates directly in on-disk order.
    real(real32), intent(in) :: fields(nz_l,save_freq,ny_l,5)
    integer, intent(out) :: iostat_out
    
    real(real64), intent(out), optional :: timings(5)

    character(len=256) :: fname
    integer(int32) :: header(6)
    integer :: istep_start,fh,myrank,ierr,filetype,nvalues,ifield
    integer :: mpi_real32,mpi_int32,sizes(3),subsizes(3),starts(3)
    integer(int64) :: nvalues64
    integer(kind=MPI_OFFSET_KIND) :: header_bytes,field_bytes,total_bytes
    real(real64) :: elapsed(5),started,total_started

    iostat_out = MPI_SUCCESS
    elapsed = 0._real64
    if (present(timings)) timings = 0._real64
    total_started = MPI_WTIME()

    ! All ranks must take the same error path before the next collective I/O.
    if (save_freq <= 0 .or. ny_g <= 0 .or. nz_g <= 0 .or. ny_l <= 0 .or. nz_l <= 0) iostat_out = -3
    if (ix0 <= 0 .or. istep_end < save_freq .or. lo_y < 1 .or. lo_z < 1) iostat_out = -3
    if (ny_l > ny_g .or. nz_l > nz_g) iostat_out = -3
    if (lo_y > ny_g-ny_l+1 .or. lo_z > nz_g-nz_l+1) iostat_out = -3
    call sync_status(comm, iostat_out)
    if (iostat_out /= MPI_SUCCESS) return

    nvalues64 = int(ny_l,int64)*int(nz_l,int64)*int(save_freq,int64)
    if (nvalues64 > int(huge(nvalues),int64)) iostat_out = -5
    call sync_status(comm, iostat_out)
    if (iostat_out /= MPI_SUCCESS) return
    nvalues = int(nvalues64)

    call MPI_TYPE_MATCH_SIZE(MPI_TYPECLASS_REAL, storage_size(1.0_real32)/8, mpi_real32, ierr)
    if (ierr == MPI_SUCCESS) call MPI_TYPE_MATCH_SIZE(MPI_TYPECLASS_INTEGER, storage_size(header(1))/8, mpi_int32, ierr)
    iostat_out = ierr
    call sync_status(comm, iostat_out)
    if (iostat_out /= MPI_SUCCESS) return

    started = MPI_WTIME()
    sizes    = [nz_g, save_freq, ny_g]
    subsizes = [nz_l, save_freq, ny_l]
    starts   = [lo_z-1, 0, lo_y-1]
    filetype = MPI_DATATYPE_NULL
    call MPI_TYPE_CREATE_SUBARRAY(3, sizes, subsizes, starts, MPI_ORDER_FORTRAN, mpi_real32, filetype, ierr)
    if (ierr == MPI_SUCCESS) call MPI_TYPE_COMMIT(filetype, ierr)
    iostat_out = ierr
    call sync_status(comm, iostat_out)
    elapsed(2) = MPI_WTIME()-started
    if (iostat_out /= MPI_SUCCESS) then
      if (filetype /= MPI_DATATYPE_NULL) call MPI_TYPE_FREE(filetype, ierr)
      return
    end if

    istep_start = istep_end - save_freq + 1
    call make_fname(istep_start, save_freq, ix0, fname)
    header_bytes = int(len(plan_magic),MPI_OFFSET_KIND) + &
                   int(size(header),MPI_OFFSET_KIND)*int(storage_size(header(1))/8,MPI_OFFSET_KIND)
    field_bytes = int(ny_g, MPI_OFFSET_KIND)*int(nz_g, MPI_OFFSET_KIND)* &
                  int(save_freq, MPI_OFFSET_KIND)*int(storage_size(1.0_real32)/8, MPI_OFFSET_KIND)
    total_bytes = header_bytes + 5_MPI_OFFSET_KIND*field_bytes

    call MPI_FILE_OPEN(comm, trim(fname), MPI_MODE_CREATE+MPI_MODE_WRONLY, MPI_INFO_NULL, fh, ierr)
    iostat_out = ierr
    call sync_status(comm, iostat_out)
    if (iostat_out /= MPI_SUCCESS) then
      call MPI_TYPE_FREE(filetype, ierr)
      return
    end if

    write_file: block
      
      call MPI_FILE_SET_SIZE(fh, total_bytes, iostat_out)
      call sync_status(comm, iostat_out)
      if (iostat_out /= MPI_SUCCESS) exit write_file

      call MPI_COMM_RANK(comm, myrank, iostat_out)
      call sync_status(comm, iostat_out)
      if (iostat_out /= MPI_SUCCESS) exit write_file
      if (myrank == 0) then
        header = [int(ny_g,int32), int(nz_g,int32), int(save_freq,int32), &
                  int(ix0,int32), int(istep_start,int32), int(istep_end,int32)]
        call MPI_FILE_WRITE_AT(fh, 0_MPI_OFFSET_KIND, plan_magic, len(plan_magic), &
                               MPI_CHARACTER, MPI_STATUS_IGNORE, iostat_out)
        if (iostat_out == MPI_SUCCESS) then
          call MPI_FILE_WRITE_AT(fh, int(len(plan_magic),MPI_OFFSET_KIND), header, size(header), &
                                 mpi_int32, MPI_STATUS_IGNORE, iostat_out)
        end if
      end if
      call sync_status(comm, iostat_out)
      if (iostat_out /= MPI_SUCCESS) exit write_file

    
      started = MPI_WTIME()
      call MPI_FILE_SET_VIEW(fh, header_bytes, mpi_real32, filetype, 'native', MPI_INFO_NULL, iostat_out)
      call sync_status(comm, iostat_out)
      elapsed(2) = elapsed(2)+MPI_WTIME()-started
      if (iostat_out /= MPI_SUCCESS) exit write_file

      do ifield=1,5
        ! The file view repeats once per global field. Offsets count
        ! this rank's visible values within each repetition.
        started = MPI_WTIME()
        call MPI_FILE_WRITE_AT_ALL(fh, int(ifield-1,MPI_OFFSET_KIND)*int(nvalues,MPI_OFFSET_KIND), &
                                   fields(:,:,:,ifield), nvalues, mpi_real32, MPI_STATUS_IGNORE, iostat_out)
        call sync_status(comm, iostat_out)
        elapsed(3) = elapsed(3)+MPI_WTIME()-started
        if (iostat_out /= MPI_SUCCESS) exit write_file
      end do
    end block write_file

    started = MPI_WTIME()
    call MPI_FILE_CLOSE(fh, ierr)
    elapsed(4) = MPI_WTIME()-started
    if (iostat_out == MPI_SUCCESS) iostat_out = ierr
    call MPI_TYPE_FREE(filetype, ierr)
    if (iostat_out == MPI_SUCCESS) iostat_out = ierr
    call sync_status(comm, iostat_out)
    if (iostat_out /= MPI_SUCCESS) return

    elapsed(5) = MPI_WTIME()-total_started
    if (present(timings)) then
      call MPI_ALLREDUCE(elapsed, timings, size(elapsed), MPI_DOUBLE_PRECISION, MPI_MAX, comm, iostat_out)
    end if
  end subroutine write_plan_file_mpi

  subroutine sync_status(comm, status)
    
    integer, intent(in) :: comm
    integer, intent(inout) :: status
    integer :: rank,source,ierr

    call MPI_COMM_RANK(comm, rank, ierr)
    if (ierr /= MPI_SUCCESS) then
      status = ierr
      return
    end if
    source = huge(source)
    if (status /= MPI_SUCCESS) source = rank
    call MPI_ALLREDUCE(MPI_IN_PLACE, source, 1, MPI_INTEGER, MPI_MIN, comm, ierr)
    if (ierr == MPI_SUCCESS .and. source /= huge(source)) call MPI_BCAST(status, 1, MPI_INTEGER, source, comm, ierr)
    if (ierr /= MPI_SUCCESS) status = ierr
  end subroutine sync_status

end module mod_plan
