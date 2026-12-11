
module mod_inlet_replay
  use, intrinsic :: iso_fortran_env, only: real32,real64,int64,error_unit
  use, intrinsic :: iso_c_binding, only: c_int,c_ptr,c_size_t,c_loc,c_funptr,c_funloc
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mpi
  use netcdf
  use mod_types, only: rp
  
  implicit none
  private
  public :: replay_init,replay_prepare,replay_prefetch,replay_apply,replay_initial_planes,replay_finalize
  public :: replay_stage_times,replay_helmholtz_rhs
  integer, parameter :: path_len=1024, copy_queue=20
  type source_file
    character(path_len) :: path=''
    integer :: component=0,nrec=0,first=0,skip=0,axis(3)=0
    real(real64), allocatable :: times(:)
  end type
  type(source_file), allocatable :: files(:)
  real(real64), allocatable :: times(:)
  real(real32), allocatable, target :: planes(:,:,:,:,:)
  !$acc declare create(planes)
  integer :: inlet_comm=MPI_COMM_NULL,group_comm=MPI_COMM_NULL
  integer :: inlet_rank=-1,group_rank=-1,group_size=0,ny=0,nz=0,capacity=0,mpi_sp
  integer :: first(2)=0,last(2)=0,active=0,left=0
  integer :: global_shape(2),group_lo(2),group_n(2),open_file(3)=0,ncid(3)=-1,varid(3)
  integer, allocatable :: extents(:,:),counts(:),displs(:)
  real(real32), allocatable :: reader_block(:,:,:,:),sendbuf(:)
  integer :: pending_start=0,pending_buffer=0,polls=0
  logical :: thread_running=.false.
  character(2048) :: read_error='' 
  real(rp) :: weight=0._rp
  real(real64) :: time_offset=0,io_seconds=0
  integer :: loads=0
  logical :: initialized=.false.,pinned=.false.
  character(64) :: variables(3)=[character(64)::'u','v','w'],time_name='time',y_name='y',z_name='z'
  interface
    function reader_start(work) bind(C,name='cans_inlet_start') result(status)
      import c_funptr,c_int
      type(c_funptr),value :: work
      integer(c_int) :: status
    end function
    function reader_ready() bind(C,name='cans_inlet_ready') result(ready)
      import c_int
      integer(c_int) :: ready
    end function
    function reader_join() bind(C,name='cans_inlet_join') result(status)
      import c_int
      integer(c_int) :: status
    end function
    function process_id() bind(C,name='getpid') result(pid)
      import c_int
      integer(c_int) :: pid
    end function
#if defined(_OPENACC) && defined(__NVCOMPILER)
    function host_register(ptr,nbytes,flags) bind(C,name='cudaHostRegister') result(status)
      import c_ptr,c_size_t,c_int
      type(c_ptr),value :: ptr
      integer(c_size_t),value :: nbytes
      integer(c_int),value :: flags
      integer(c_int) :: status
    end function
    function host_unregister(ptr) bind(C,name='cudaHostUnregister') result(status)
      import c_ptr,c_int
      type(c_ptr),value :: ptr
      integer(c_int) :: status
    end function
#endif
  end interface
contains
  subroutine fail(message)
    character(*),intent(in) :: message
    integer :: ierr,rank
    call MPI_COMM_RANK(MPI_COMM_WORLD,rank,ierr)
    write(error_unit,'(a,i0,2a)') 'ERROR inlet replay, rank ',rank,': ',trim(message)
    call MPI_ABORT(MPI_COMM_WORLD,1,ierr)
    error stop
  end subroutine

  subroutine nc_check(status,context)
    integer,intent(in) :: status
    character(*),intent(in) :: context
    if(status/=nf90_noerr) call fail(trim(context)//': '//trim(nf90_strerror(status)))
  end subroutine

  function shell_quote(value) result(quoted)
    character(*),intent(in) :: value
    character(:),allocatable :: quoted
    integer :: i
    quoted=achar(39)
    do i=1,len_trim(value)
      if(value(i:i)==achar(39)) then
        quoted=quoted//achar(39)//achar(34)//achar(39)//achar(34)//achar(39)
      else
        quoted=quoted//value(i:i)
      end if
    end do
    quoted=quoted//achar(39)
  end function

  ! Only inlet rank zero scans the directory and reads time/shape metadata.
  ! A unique temporary list avoids shell glob ordering and concurrent-run races.
  subroutine catalogue(directory)
    character(*),intent(in) :: directory
    character(path_len) :: path,tmpdir,listpath
    character(80) :: suffix
    type(source_file) :: item,swap
    type(source_file),allocatable :: grown(:)
    real(real64),allocatable :: axis_times(:),joined(:),reference(:)
    integer :: clock,unit,ios,status,command_status,id,tid,tdim,ydim,zdim,dims(3),ndims
    integer :: c,i,j,n,old,new_n,skip,nitems,found,xtype
    call get_environment_variable('TMPDIR',tmpdir,status=status)
    if(status/=0.or.len_trim(tmpdir)==0) tmpdir='/tmp'
    call system_clock(clock)
    write(suffix,'(i0,a,i0)') process_id(),'-',clock
    listpath=trim(tmpdir)//'/cans-inlets-'//trim(suffix)//'.list'
    open(newunit=unit,file=trim(listpath),status='new',action='write',iostat=ios)
    if(ios/=0) call fail('cannot create temporary inlet file list')
    close(unit)
    call execute_command_line('find -L '//shell_quote(directory)// &
      ' -maxdepth 1 -type f -name '//shell_quote('*.nc')//' -print > '//shell_quote(listpath), &
      exitstat=status,cmdstat=command_status)
    if(status/=0.or.command_status/=0) call fail('cannot list NetCDF files in '//trim(directory))
    allocate(files(0))
    open(newunit=unit,file=trim(listpath),status='old',action='read',iostat=ios)
    if(ios/=0) call fail('cannot read temporary inlet file list')
    do
      read(unit,'(a)',iostat=ios) path
      if(ios<0) exit
      if(ios/=0) call fail('cannot read inlet file list')
      call nc_check(nf90_open(trim(path),nf90_nowrite,id),'open '//trim(path))
      found=0
      do c=1,3
        if(nf90_inq_varid(id,trim(variables(c)),j)==nf90_noerr) found=found+1
      end do
      if(found==0) then
        call nc_check(nf90_close(id),'close '//trim(path))
        cycle
      end if
      call nc_check(nf90_inq_varid(id,trim(time_name),tid),'time variable in '//trim(path))
      call nc_check(nf90_inquire_variable(id,tid,ndims=ndims),'time rank')
      if(ndims/=1) call fail('time must be one-dimensional: '//trim(path))
      call nc_check(nf90_inquire_variable(id,tid,dimids=dims(1:1)),'time dimension')
      tdim=dims(1)
      call nc_check(nf90_inquire_dimension(id,tdim,len=n),'time length')
      if(n<1) call fail('empty time axis: '//trim(path))
      allocate(axis_times(n))
      call nc_check(nf90_get_var(id,tid,axis_times),'read times from '//trim(path))
      if(any(.not.ieee_is_finite(axis_times))) call fail('non-finite time in '//trim(path))
      if(any(axis_times(2:)<=axis_times(:n-1))) call fail('times must increase strictly in '//trim(path))
      call nc_check(nf90_inq_dimid(id,trim(y_name),ydim),'Y dimension in '//trim(path))
      call nc_check(nf90_inq_dimid(id,trim(z_name),zdim),'Z dimension in '//trim(path))
      call nc_check(nf90_inquire_dimension(id,ydim,len=j),'Y length')
      if(j/=global_shape(1)) call fail('Y size differs from simulation in '//trim(path))
      call nc_check(nf90_inquire_dimension(id,zdim,len=j),'Z length')
      if(j/=global_shape(2)) call fail('Z size differs from simulation in '//trim(path))
      do c=1,3
        if(nf90_inq_varid(id,trim(variables(c)),j)/=nf90_noerr) cycle
        call nc_check(nf90_inquire_variable(id,j,ndims=ndims,xtype=xtype),'velocity rank/type')
        if(ndims/=3) call fail('velocity must have exactly time/Y/Z dimensions: '//trim(path))
        if(xtype/=nf90_float.and.xtype/=nf90_double) call fail('velocity must be float or double: '//trim(path))
        call nc_check(nf90_inquire_variable(id,j,dimids=dims),'velocity dimensions')
        item%axis=0
        do i=1,3
          if(dims(i)==ydim) item%axis(1)=i
          if(dims(i)==zdim) item%axis(2)=i
          if(dims(i)==tdim) item%axis(3)=i
        end do
        if(any(item%axis==0)) call fail('unexpected velocity dimensions in '//trim(path))
        item%path=path; item%component=c; item%nrec=n; item%times=axis_times
        nitems=size(files)
        allocate(grown(nitems+1))
        grown(:nitems)=files; grown(nitems+1)=item
        call move_alloc(grown,files)
      end do
      deallocate(axis_times)
      call nc_check(nf90_close(id),'close '//trim(path))
    end do
    close(unit,status='delete')
    ! Sort by component and physical starting time, never by filename.
    do i=2,size(files)
      j=i
      do while(j>1)
        if(files(j)%component>files(j-1)%component) exit
        if(files(j)%component==files(j-1)%component) then
          if(files(j)%times(1)>=files(j-1)%times(1)) exit
        end if
        swap=files(j-1); files(j-1)=files(j); files(j)=swap
        j=j-1
      end do
    end do
    do c=1,3
      allocate(joined(0))
      do i=1,size(files)
        if(files(i)%component/=c) cycle
        old=size(joined); skip=0
        if(old>0) then
          ! A shared endpoint between consecutive files is allowed once.
          if(files(i)%times(1)==joined(old)) skip=1
          if(files(i)%times(1)<joined(old)) call fail('overlapping time ranges: '//trim(files(i)%path))
        end if
        new_n=files(i)%nrec-skip
        if(new_n==0) call fail('file adds no new times: '//trim(files(i)%path))
        files(i)%first=old+1; files(i)%skip=skip
        joined=[joined,files(i)%times(skip+1:)]
      end do
      if(size(joined)<2) call fail('each velocity requires at least two source times')
      if(c==1) then
        reference=joined
      else
        if(size(joined)/=size(reference)) call fail('u/v/w time axes have different lengths')
        if(any(abs(joined-reference)>8*epsilon(1._real64)*max(1._real64,abs(reference)))) &
          call fail('u/v/w time axes differ')
      end if
      deallocate(joined)
    end do
    call move_alloc(reference,times)
    do i=1,size(files)
      deallocate(files(i)%times)
    end do
  end subroutine

  subroutine replay_init(directory,nblock,nreaders,offset,ng,lo,n,on_inlet,var_names,t_name,y_dim,z_dim)
    character(*),intent(in) :: directory,var_names(3),t_name,y_dim,z_dim
    integer,intent(in) :: nblock,nreaders,ng(3),lo(3),n(3)
    real(real64),intent(in) :: offset
    logical,intent(in) :: on_inlet
    integer :: ierr,color,nranks,i,nfiles,nt,metadata(7),key,group_id,readers
#if defined(_OPENACC) && defined(__NVCOMPILER)
    integer :: status
#endif
    integer(int64) :: total
    if(initialized) call fail('replay_init called twice')
    if(nblock<2.or.nreaders<1) call fail('buffer_planes >= 2 and readers >= 1 are required')
    if(.not.ieee_is_finite(offset)) call fail('non-finite source time offset')
    color=MPI_UNDEFINED
    if(on_inlet) color=1
    key=(lo(3)-1)*ng(2)+lo(2)-1
    call MPI_COMM_SPLIT(MPI_COMM_WORLD,color,key,inlet_comm,ierr)
    if(.not.on_inlet) return
    initialized=.true.; global_shape=ng(2:3); ny=n(2); nz=n(3); time_offset=offset
    capacity=nblock; variables=var_names; time_name=t_name; y_name=y_dim; z_name=z_dim
    call MPI_COMM_RANK(inlet_comm,inlet_rank,ierr)
    call MPI_COMM_SIZE(inlet_comm,nranks,ierr)
    if(inlet_rank==0) call catalogue(directory)
    if(inlet_rank==0) then
      nfiles=size(files); nt=size(times)
    end if
    call MPI_BCAST(nfiles,1,MPI_INTEGER,0,inlet_comm,ierr)
    call MPI_BCAST(nt,1,MPI_INTEGER,0,inlet_comm,ierr)
    if(inlet_rank/=0) allocate(files(nfiles),times(nt))
    call MPI_BCAST(times,nt,MPI_DOUBLE_PRECISION,0,inlet_comm,ierr)
    do i=1,nfiles
      if(inlet_rank==0) metadata=[files(i)%component,files(i)%nrec,files(i)%first,files(i)%skip,files(i)%axis]
      call MPI_BCAST(files(i)%path,path_len,MPI_CHARACTER,0,inlet_comm,ierr)
      call MPI_BCAST(metadata,7,MPI_INTEGER,0,inlet_comm,ierr)
      files(i)%component=metadata(1); files(i)%nrec=metadata(2)
      files(i)%first=metadata(3); files(i)%skip=metadata(4); files(i)%axis=metadata(5:7)
    end do
    readers=min(nreaders,nranks)
    group_id=inlet_rank*readers/nranks
    call MPI_COMM_SPLIT(inlet_comm,group_id,inlet_rank,group_comm,ierr)
    call MPI_COMM_RANK(group_comm,group_rank,ierr)
    call MPI_COMM_SIZE(group_comm,group_size,ierr)
    allocate(extents(4,group_size),counts(group_size),displs(group_size))
    call MPI_ALLGATHER([lo(2),lo(3),ny,nz],4,MPI_INTEGER,extents,4,MPI_INTEGER,group_comm,ierr)
    group_lo=[minval(extents(1,:)),minval(extents(2,:))]
    group_n=[maxval(extents(1,:)+extents(3,:))-group_lo(1), &
             maxval(extents(2,:)+extents(4,:))-group_lo(2)]
    total=0
    do i=1,group_size
      if(int(extents(3,i),int64)*extents(4,i)*capacity>huge(1)) call fail('MPI block count overflow; reduce buffer_planes')
      counts(i)=extents(3,i)*extents(4,i)*capacity
      if(total+counts(i)>huge(1)) call fail('reader block too large; increase readers or reduce buffer_planes')
      displs(i)=int(total); total=total+counts(i)
    end do
    if(group_rank==0) then
      allocate(reader_block(group_n(1),group_n(2),capacity,3),sendbuf(total))
    else
      allocate(sendbuf(1))
    end if
    call MPI_TYPE_MATCH_SIZE(MPI_TYPECLASS_REAL,4,mpi_sp,ierr)
    allocate(planes(ny,nz,capacity,3,2))
#if defined(_OPENACC) && defined(__NVCOMPILER)
    status=host_register(c_loc(planes),int(size(planes,kind=int64)*4,c_size_t),0_c_int)
    pinned=status==0
    if(.not.pinned.and.inlet_rank==0) print*, 'Inlet: pinned RAM unavailable; using pageable RAM.'
#endif
    if(inlet_rank==0) then
      print*, 'NetCDF inlet: ',nt,' times, ',readers,' readers, ',capacity,' planes per GPU buffer.'
      print*, 'Source time interval: ',times(1),times(nt),'; source time = simulation time + ',offset
    end if
  end subroutine

  integer function bracket(sim_time) result(index)
    real(real64),intent(in) :: sim_time
    real(real64) :: t,tol
    integer :: low,high,mid
    t=sim_time+time_offset
    tol=8*epsilon(1._real64)*max(1._real64,abs(t),abs(times(1)),abs(times(size(times))))
    if(.not.ieee_is_finite(t)) call fail('non-finite requested time')
    if(t<times(1)-tol.or.t>times(size(times))+tol) call fail('requested time is outside available inlet data')
    low=1; high=size(times)
    do while(high-low>1)
      mid=(low+high)/2
      if(times(mid)<=t) then
        low=mid
      else
        high=mid
      end if
    end do
    index=low
  end function

  subroutine replay_stage_times(t,dt,rkpar,stage_times)
    real(rp),intent(in) :: t,dt,rkpar(2,3)
    real(real64),intent(out) :: stage_times(0:3)
    integer :: i,index
    stage_times(0)=real(t,real64)
    do i=1,3
      stage_times(i)=stage_times(i-1)+real(sum(rkpar(:,i)),real64)*real(dt,real64)
    end do
    stage_times(3)=real(t+dt,real64)
    if(initialized) index=bracket(stage_times(3)) ! fail before advancing the solution
  end subroutine

  ! This path may run on the worker. It must never call MPI, including on error.
  logical function read_ok(status,context) result(ok)
    integer,intent(in) :: status
    character(*),intent(in) :: context
    ok=status==nf90_noerr
    if(.not.ok) read_error=trim(context)//': '//trim(nf90_strerror(status))
  end function

  subroutine read_component(component,start_record,nrecords,slab)
    integer,intent(in) :: component,start_record,nrecords
    real(real32),intent(out) :: slab(:,:,:)
    integer :: record,dest,i,amount,local_record,start(3),count(3),mapping(3),a,status
    real(real32) :: scale,offset,fill
    logical :: has_fill
    record=start_record; dest=1
    slab=0
    do while(dest<=nrecords)
      i=1
      do while(i<=size(files))
        if(files(i)%component==component) then
          if(record>=files(i)%first.and.record<files(i)%first+files(i)%nrec-files(i)%skip) exit
        end if
        i=i+1
      end do
      if(i>size(files)) then
        read_error='source record not found'
        return
      end if
      if(open_file(component)/=i) then
        if(ncid(component)/=-1) then
          if(.not.read_ok(nf90_close(ncid(component)),'close source block')) return
        end if
        if(.not.read_ok(nf90_open(trim(files(i)%path),nf90_nowrite,ncid(component)),'open '//trim(files(i)%path))) return
        if(.not.read_ok(nf90_inq_varid(ncid(component),trim(variables(component)),varid(component)),'velocity variable')) return
        open_file(component)=i
      end if
      local_record=record-files(i)%first+1+files(i)%skip
      amount=min(nrecords-dest+1,files(i)%nrec-local_record+1)
      start=1; count=1; mapping=1
      a=files(i)%axis(1); start(a)=group_lo(1); count(a)=group_n(1); mapping(a)=1
      a=files(i)%axis(2); start(a)=group_lo(2); count(a)=group_n(2); mapping(a)=group_n(1)
      a=files(i)%axis(3); start(a)=local_record; count(a)=amount; mapping(a)=group_n(1)*group_n(2)
      if(.not.read_ok(nf90_get_var(ncid(component),varid(component),slab(:,:,dest:dest+amount-1), &
                                start=start,count=count,map=mapping),'read '//trim(files(i)%path))) return
      ! Unlike Python/xarray, the Fortran API does not decode scale/offset.
      scale=1; offset=0
      status=nf90_get_att(ncid(component),varid(component),'scale_factor',scale)
      if(status==nf90_enotatt) scale=1
      if(status/=nf90_noerr.and.status/=nf90_enotatt) then
        if(.not.read_ok(status,'scale_factor')) return
      end if
      status=nf90_get_att(ncid(component),varid(component),'add_offset',offset)
      if(status==nf90_enotatt) offset=0
      if(status/=nf90_noerr.and.status/=nf90_enotatt) then
        if(.not.read_ok(status,'add_offset')) return
      end if
      status=nf90_get_att(ncid(component),varid(component),'_FillValue',fill)
      if(status/=nf90_noerr.and.status/=nf90_enotatt) then
        if(.not.read_ok(status,'_FillValue')) return
      end if
      has_fill=status==nf90_noerr
      if(has_fill) then
        if(any(slab(:,:,dest:dest+amount-1)==fill)) then
          read_error='missing velocity values in '//trim(files(i)%path)
          return
        end if
      end if
      if(any(.not.ieee_is_finite(slab(:,:,dest:dest+amount-1)))) then
        read_error='non-finite velocity in '//trim(files(i)%path)
        return
      end if
      if(.not.ieee_is_finite(scale).or..not.ieee_is_finite(offset)) then
        read_error='non-finite scale/offset in '//trim(files(i)%path)
        return
      end if
      if(scale/=1.or.offset/=0) then
        slab(:,:,dest:dest+amount-1)=scale*slab(:,:,dest:dest+amount-1)+offset
        if(any(.not.ieee_is_finite(slab(:,:,dest:dest+amount-1)))) then
          read_error='non-finite decoded velocity in '//trim(files(i)%path)
          return
        end if
      end if
      dest=dest+amount; record=record+amount
    end do
  end subroutine

  ! A single serial NetCDF/HDF5 caller exists at a time, even on readers.
  ! The main thread joins the worker before touching its handles or buffers.
  subroutine read_job() bind(C)
    integer :: c,nrecords
    nrecords=min(capacity,size(times)-pending_start+1)
    do c=1,3
      call read_component(c,pending_start,nrecords,reader_block(:,:,:,c))
      if(len_trim(read_error)>0) return
    end do
  end subroutine

  subroutine distribute_buffer(buffer,start_record)
    integer,intent(in) :: buffer,start_record
    integer :: c,r,j,k,l,pos,j0,k0,nrecords,ierr,q
    q=copy_queue+buffer
    !$acc wait(q)
    nrecords=min(capacity,size(times)-start_record+1)
    do c=1,3
      if(group_rank==0) then
        do r=1,group_size
          pos=displs(r); j0=extents(1,r)-group_lo(1); k0=extents(2,r)-group_lo(2)
          do l=1,capacity
            do k=1,extents(4,r)
              do j=1,extents(3,r)
                pos=pos+1
                sendbuf(pos)=reader_block(j+j0,k+k0,l,c)
              end do
            end do
          end do
        end do
      end if
      call MPI_SCATTERV(sendbuf,counts,displs,mpi_sp,planes(:,:,:,c,buffer),ny*nz*capacity, &
                        mpi_sp,0,group_comm,ierr)
      if(ierr/=MPI_SUCCESS) call fail('MPI distribution of inlet planes failed')
    end do
    !$acc wait(1) async(q)
    !$acc update device(planes(:,:,:,:,buffer)) async(q)
    first(buffer)=start_record; last(buffer)=start_record+nrecords-1
    loads=loads+1
  end subroutine

  subroutine finish_read()
    integer :: status
    real(real64) :: started
    started=MPI_WTIME()
    if(group_rank==0) then
      if(thread_running) then
        status=reader_join()
        if(status/=0) call fail('cannot join inlet reader thread')
        thread_running=.false.
      end if
      if(len_trim(read_error)>0) call fail(trim(read_error))
    end if
    call distribute_buffer(pending_buffer,pending_start)
    pending_start=0; pending_buffer=0; polls=0
    ! Includes exposed join/distribution, not time spent computing concurrently.
    io_seconds=io_seconds+max(0._real64,MPI_WTIME()-started)
  end subroutine

  subroutine load_buffer(buffer,start_record)
    integer,intent(in) :: buffer,start_record
    real(real64) :: started
    if(pending_start/=0) call fail('internal concurrent inlet read')
    pending_start=start_record; pending_buffer=buffer
    if(group_rank==0) then
      read_error=''
      started=MPI_WTIME()
      call read_job()
      io_seconds=io_seconds+MPI_WTIME()-started
    end if
    call finish_read()
  end subroutine

  subroutine replay_prepare(sim_time)
    real(real64),intent(in) :: sim_time
    integer :: index,b,start_record,q
    if(.not.initialized) return
    index=bracket(sim_time)
    if(pending_start>0) then
      if(.not.((index>=first(1).and.index+1<=last(1)).or. &
               (index>=first(2).and.index+1<=last(2)))) call finish_read()
    end if
    b=0
    if(index>=first(1).and.index+1<=last(1)) b=1
    if(index>=first(2).and.index+1<=last(2)) b=2
    if(b==0) then
      b=1
      if(active==1) b=2
      start_record=1+((index-1)/(capacity-1))*(capacity-1)
      call load_buffer(b,start_record)
    end if
    active=b; left=index-first(b)+1
    weight=real(max(0._real64,min(1._real64, &
      (sim_time+time_offset-times(index))/(times(index+1)-times(index)))),rp)
    q=copy_queue+b
    !$acc wait(q) async(1)
  end subroutine

  ! Start disk prefetch halfway through the active block. Poll only once every
  ! 32 calls; replay_prepare joins immediately if the next block is needed sooner.
  ! A CPU reader thread spans multiple solver iterations without issuing MPI.
  subroutine replay_prefetch()
    integer :: next_start,b,ready,ierr,status
    real(real64) :: started
    if(.not.initialized.or.active==0) return
    if(pending_start>0) then
      polls=polls+1
      if(mod(polls,32)/=0) return
      if(group_rank==0) then
        ready=1
        if(thread_running) ready=reader_ready()
      end if
      call MPI_BCAST(ready,1,MPI_INTEGER,0,group_comm,ierr)
      if(ready/=0) call finish_read()
      return
    end if
    if(left<max(1,capacity/2).or.last(active)==size(times)) return
    next_start=last(active); b=3-active
    if(first(b)==next_start) return
    pending_start=next_start; pending_buffer=b; polls=0
    if(group_rank==0) then
      read_error=''
      status=reader_start(c_funloc(read_job))
      thread_running=status==0
      if(.not.thread_running) then
        if(inlet_rank==0) print*, 'Inlet: reader thread unavailable; using synchronous loading.'
        started=MPI_WTIME()
        call read_job() ! synchronous fallback
        io_seconds=io_seconds+MPI_WTIME()-started
      end if
    end if
  end subroutine

  ! Fuse interpolation with the existing staggered velocity boundary update.
  subroutine replay_apply(u,v,w,impose_normal)
    real(rp),intent(inout) :: u(0:,0:,0:),v(0:,0:,0:),w(0:,0:,0:)
    logical,intent(in) :: impose_normal
    integer :: j,k,b,l
    real(rp) :: a,ua,va,wa
    if(.not.initialized.or.active==0) call fail('inlet boundary used before replay_prepare')
    b=active; l=left; a=weight
    !$acc parallel loop collapse(2) default(present) private(ua,va,wa) async(1)
    do k=1,nz
      do j=1,ny
        ua=(1._rp-a)*real(planes(j,k,l,1,b),rp)+a*real(planes(j,k,l+1,1,b),rp)
        va=(1._rp-a)*real(planes(j,k,l,2,b),rp)+a*real(planes(j,k,l+1,2,b),rp)
        wa=(1._rp-a)*real(planes(j,k,l,3,b),rp)+a*real(planes(j,k,l+1,3,b),rp)
        if(impose_normal) u(0,j,k)=ua
        v(0,j,k)=-v(1,j,k)+2._rp*va
        w(0,j,k)=-w(1,j,k)+2._rp*wa
      end do
    end do
  end subroutine

  ! Dynamic Dirichlet contribution for fully implicit diffusion. Signs and
  ! factors match bc_rhs in initsolver (normal face, tangential cell centers).
  subroutine replay_helmholtz_rhs(dxi,rhsu,rhsv,rhsw)
    real(rp),intent(in) :: dxi
    real(rp),intent(inout) :: rhsu(:,:,0:),rhsv(:,:,0:),rhsw(:,:,0:)
    integer :: j,k,b,l
    real(rp) :: a,factor
    if(.not.initialized) return
    if(active==0) call fail('Helmholtz inlet used before replay_prepare')
    b=active; l=left; a=weight; factor=-dxi**2
    !$acc parallel loop collapse(2) default(present) async(1)
    do k=1,nz
      do j=1,ny
        rhsu(j,k,0)=factor*((1._rp-a)*real(planes(j,k,l,1,b),rp)+a*real(planes(j,k,l+1,1,b),rp))
        rhsv(j,k,0)=2*factor*((1._rp-a)*real(planes(j,k,l,2,b),rp)+a*real(planes(j,k,l+1,2,b),rp))
        rhsw(j,k,0)=2*factor*((1._rp-a)*real(planes(j,k,l,3,b),rp)+a*real(planes(j,k,l+1,3,b),rp))
      end do
    end do
  end subroutine

  ! Initial extrusion is separate from runtime replay; broadcast along X when
  ! an X decomposition is used. Pressure is initialized to zero by initflow.
  subroutine replay_initial_planes(ng,lo,n,u0,v0,w0)
    integer,intent(in) :: ng(3),lo(3),n(3)
    real(real32),intent(out) :: u0(n(2),n(3)),v0(n(2),n(3)),w0(n(2),n(3))
    integer :: ierr,comm,j,k,q,sp_type
    call MPI_COMM_SPLIT(MPI_COMM_WORLD,(lo(3)-1)*ng(2)+lo(2)-1,lo(1),comm,ierr)
    call MPI_TYPE_MATCH_SIZE(MPI_TYPECLASS_REAL,4,sp_type,ierr)
    if(initialized) then
      if(active==0) call fail('initial planes requested before replay_prepare')
      q=copy_queue+active
      !$acc wait(q)
      do k=1,nz
        do j=1,ny
          u0(j,k)=real((1._rp-weight)*planes(j,k,left,1,active)+weight*planes(j,k,left+1,1,active),real32)
          v0(j,k)=real((1._rp-weight)*planes(j,k,left,2,active)+weight*planes(j,k,left+1,2,active),real32)
          w0(j,k)=real((1._rp-weight)*planes(j,k,left,3,active)+weight*planes(j,k,left+1,3,active),real32)
        end do
      end do
    end if
    call MPI_BCAST(u0,size(u0),sp_type,0,comm,ierr)
    call MPI_BCAST(v0,size(v0),sp_type,0,comm,ierr)
    call MPI_BCAST(w0,size(w0),sp_type,0,comm,ierr)
    call MPI_COMM_FREE(comm,ierr)
  end subroutine

  subroutine replay_finalize()
    integer :: c,ierr,status
    real(real64) :: io_max
    if(.not.initialized) return
    !$acc wait
    if(group_rank==0.and.thread_running) then
      status=reader_join()
      if(status/=0) call fail('cannot join inlet reader thread at shutdown')
      thread_running=.false.
    end if
    if(group_rank==0.and.len_trim(read_error)>0) call fail(trim(read_error))
    do c=1,3
      if(ncid(c)/=-1) call nc_check(nf90_close(ncid(c)),'close inlet')
    end do
#if defined(_OPENACC) && defined(__NVCOMPILER)
    if(pinned) status=host_unregister(c_loc(planes))
#endif
    call MPI_REDUCE(io_seconds,io_max,1,MPI_DOUBLE_PRECISION,MPI_MAX,0,inlet_comm,ierr)
    if(inlet_rank==0) print*, 'Inlet: ',loads,' block loads; max exposed CPU loading time (s): ',io_max
    deallocate(planes,files,times,extents,counts,displs,sendbuf)
    if(allocated(reader_block)) deallocate(reader_block)
    call MPI_COMM_FREE(group_comm,ierr)
    call MPI_COMM_FREE(inlet_comm,ierr)
    initialized=.false.; pinned=.false.; active=0; first=0; last=0
    ncid=-1; open_file=0; loads=0; io_seconds=0
    pending_start=0; pending_buffer=0; polls=0; read_error=''
  end subroutine
end module mod_inlet_replay
