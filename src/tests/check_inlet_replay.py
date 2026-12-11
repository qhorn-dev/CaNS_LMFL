#!/usr/bin/env python3
"""Exercise the real NetCDF/MPI replay, including OpenACC on the host device.
Requires mpifort, mpiexec, nf-config, numpy and netCDF4. No CaNS backend stubs.
"""
from pathlib import Path
import os
import shlex
import subprocess
import tempfile
import numpy as np
from netCDF4 import Dataset

SRC = Path(__file__).resolve().parents[1]
TIMES = np.array([0., .07, .12, .23, .31, .5, .9, 1.25, 2.])


def fixtures(directory, problem=None):
    directory.mkdir(exist_ok=True)
    for f in directory.glob('*.nc'):
        f.unlink()
    cuts = {'u': [(0, 4), (4, 9)], 'v': [(0, 6), (5, 9)], 'w': [(0, 2), (2, 7), (7, 9)]}
    orders = {'u': ('time', 'z', 'y'), 'v': ('y', 'time', 'z'), 'w': ('z', 'y', 'time')}
    for c, var in enumerate('uvw', 1):
        for block, (begin, end) in enumerate(cuts[var]):
            with Dataset(directory / f'planes_reverse_{9-block}_{var}.nc', 'w') as ds:
                for dim, length in [('time', end-begin), ('y', 11), ('z', 4)]:
                    ds.createDimension(dim, length)
                t = ds.createVariable('time', 'f8', ('time',))
                axis = TIMES[begin:end].copy()
                if problem == 'mismatched_times' and var == 'v':
                    axis += .001
                if problem == 'nonmonotonic' and var == 'u' and block == 0:
                    axis[2] = axis[1]
                t[:] = axis
                q = ds.createVariable(var, 'f4', orders[var], fill_value=np.float32(-9999))
                if var == 'v':
                    q.scale_factor = np.float32(2)
                    q.add_offset = np.float32(1)
                data = c + np.arange(1, 12)[None, None, :]*3 + np.arange(1, 5)[None, :, None]*7 + TIMES[begin:end, None, None]**2
                if (problem == 'missing_values' or (problem == 'late_missing_values' and block == 1)) and var == 'u':
                    data[:] = -9999
                q[:] = np.transpose(data, [('time', 'z', 'y').index(x) for x in orders[var]])


DRIVER = '''program test_replay
  use mpi
  use ieee_arithmetic, only: ieee_is_finite
  use iso_fortran_env, only: real32,real64
  use mod_types, only: rp
  use mod_inlet_replay
#if !defined(_OPENACC)
  use mod_bound, only: bounduvw
  use mod_common_mpi, only: halo
#endif
  implicit none
  integer :: ierr,rank,np,n(3),ng(3),lo(3),r,b,readers,mode,j,k,s,phase,yneighbor
  integer :: nb(0:1,3),provided,poll,status
  logical :: edges(0:1,3)
  character :: cbc(0:1,3,3)
  real(rp) :: dz(0:5),bc(0:1,3,3)
  real(rp),allocatable :: u(:,:,:),v(:,:,:),w(:,:,:)
  real(real32),allocatable :: u0(:,:),v0(:,:),w0(:,:)
  real(rp),allocatable :: rhsu(:,:,:),rhsv(:,:,:),rhsw(:,:,:)
  real(real64) :: stage(0:3),src,expected,error,global_error,times(9),fraction,square
  real(rp) :: coeff(2,3),dt(4),t
  character(1024) :: directory,arg
  character(64) :: variables(3)
  interface
    function usleep(usec) bind(C,name='usleep') result(status)
      use iso_c_binding, only: c_int
      integer(c_int),value :: usec
      integer(c_int) :: status
    end function
  end interface
  call MPI_INIT_THREAD(MPI_THREAD_FUNNELED,provided,ierr)
  call MPI_COMM_RANK(MPI_COMM_WORLD,rank,ierr)
  call MPI_COMM_SIZE(MPI_COMM_WORLD,np,ierr)
  call get_command_argument(1,directory)
  call get_command_argument(2,arg); read(arg,*) b
  call get_command_argument(3,arg); read(arg,*) readers
  call get_command_argument(4,arg); read(arg,*) mode
  ng=[6,11,4]; lo=1; n=ng
  r=rank
  if(mode==1) then
    n(1)=3; lo(1)=1+(rank/2)*3; r=mod(rank,2)
    lo(2)=1+r*ng(2)/2; n(2)=(r+1)*ng(2)/2-lo(2)+1
  else
    lo(2)=1+r*ng(2)/np; n(2)=(r+1)*ng(2)/np-lo(2)+1
  end if
  variables=[character(64)::'u','v','w']
  allocate(u(0:n(1)+1,0:n(2)+1,0:n(3)+1),v(0:n(1)+1,0:n(2)+1,0:n(3)+1), &
           w(0:n(1)+1,0:n(2)+1,0:n(3)+1),u0(n(2),n(3)),v0(n(2),n(3)),w0(n(2),n(3)))
  coeff=reshape([32._rp/60,0._rp,25._rp/60,-17._rp/60,45._rp/60,-25._rp/60],[2,3])
  times=[0._real64,.07_real64,.12_real64,.23_real64,.31_real64,.5_real64,.9_real64,1.25_real64,2._real64]
  dt=[.03_rp,.17_rp,.06_rp,.4_rp]
  allocate(rhsu(n(2),n(3),0:1),rhsv(n(2),n(3),0:1),rhsw(n(2),n(3),0:1))
  rhsu=123; rhsv=123; rhsw=123
  u=-4; v=2; w=3; error=0
  dz=1; bc=0; cbc='N'; cbc(0,1,1)='I'; edges=.false.; edges(0,1)=.true.; nb=MPI_PROC_NULL
#if !defined(_OPENACC)
  if(mode==0) then
    nb(0,2)=modulo(rank-1,np); nb(1,2)=modulo(rank+1,np)
    call MPI_TYPE_VECTOR((n(2)+2)*(n(3)+2),1,n(1)+2,MPI_DOUBLE_PRECISION,halo(1,1),ierr)
    call MPI_TYPE_VECTOR(n(3)+2,n(1)+2,(n(1)+2)*(n(2)+2),MPI_DOUBLE_PRECISION,halo(2,1),ierr)
    call MPI_TYPE_CONTIGUOUS((n(1)+2)*(n(2)+2),MPI_DOUBLE_PRECISION,halo(3,1),ierr)
    do j=1,3
      call MPI_TYPE_COMMIT(halo(j,1),ierr)
    end do
  end if
#endif
  !$acc enter data copyin(u,v,w,rhsu,rhsv,rhsw)
  ! Reinitialize at a nonzero simulation time to exercise restart reconstruction.
  do phase=1,2
    t=0
    if(phase==2) t=.29_rp
    call replay_init(trim(directory),b,readers,.07_real64,ng,lo,n,lo(1)==1,variables,'time','y','z')
    call replay_prepare(real(t,real64))
    call replay_initial_planes(ng,lo,n,u0,v0,w0)
    if(any(.not.ieee_is_finite(u0)).or.any(.not.ieee_is_finite(v0)).or.any(.not.ieee_is_finite(w0))) stop 9
    src=real(t,real64)+.07_real64
    call source_square(src,square)
    do k=1,n(3)
      do j=1,n(2)
        expected=1+3*(j+lo(2)-1)+7*k+square
        error=max(error,abs(real(u0(j,k),real64)-expected))
        error=max(error,abs(real(v0(j,k),real64)-expected-1))
        error=max(error,abs(real(w0(j,k),real64)-expected-2))
      end do
    end do
    do s=1,4
      call replay_stage_times(t,dt(s),coeff,stage)
      error=max(error,abs(stage(1)-(real(t,real64)+8._real64/15*dt(s))))
      error=max(error,abs(stage(2)-(real(t,real64)+2._real64/3*dt(s))))
      do r=1,3
        call replay_prepare(stage(r))
#if !defined(_OPENACC)
        if(mode==0) then
          call bounduvw(cbc,n,1,1,bc,nb,edges,[1._rp,1._rp,1._rp],dz,dz,u,v,w,.false.)
        else
          if(lo(1)==1) call replay_apply(u,v,w,.true.)
        end if
#else
        if(lo(1)==1) call replay_apply(u,v,w,.true.)
#endif
        if(lo(1)==1) call replay_helmholtz_rhs(2._rp,rhsu,rhsv,rhsw)
        !$acc wait(1)
        !$acc update self(u,v,w,rhsu,rhsv,rhsw)
        if(any(.not.ieee_is_finite(u)).or.any(.not.ieee_is_finite(v)).or.any(.not.ieee_is_finite(w))) stop 9
        src=stage(r)+.07_real64
        call source_square(src,square)
        if(lo(1)==1) then
          do k=1,n(3)
            do j=1,n(2)
              expected=1+3*(j+lo(2)-1)+7*k+square
              error=max(error,abs(u(0,j,k)-expected))
              error=max(error,abs(v(0,j,k)-(-2+2*(expected+1))))
              error=max(error,abs(w(0,j,k)-(-3+2*(expected+2))))
              error=max(error,abs(rhsu(j,k,0)+4*expected))
              error=max(error,abs(rhsv(j,k,0)+8*(expected+1)))
              error=max(error,abs(rhsw(j,k,0)+8*(expected+2)))
              error=max(error,abs(rhsu(j,k,1)-123))
            end do
          end do
        end if
#if !defined(_OPENACC)
        if(mode==0) then
          yneighbor=modulo(lo(2)-2,ng(2))+1
          expected=1+3*yneighbor+7+square
          error=max(error,abs(u(0,0,1)-expected))
          yneighbor=modulo(lo(2)+n(2)-1,ng(2))+1
          expected=1+3*yneighbor+7+square
          error=max(error,abs(u(0,n(2)+1,1)-expected))
        end if
#endif
        call replay_prefetch()
        ! Give the disk worker time to finish while the solver would compute.
        if(s==1.and.r==1) then
          status=usleep(20000)
          do poll=1,32
            call replay_prefetch()
          end do
        end if
      end do
      t=t+dt(s)
    end do
    call replay_prepare(1.93_real64) ! final endpoint
    if(lo(1)==1) call replay_apply(u,v,w,.false.)
    !$acc wait(1)
    !$acc update self(v,w)
    if(lo(1)==1) then
      expected=-2+2*(2+3*lo(2)+7+4)
      error=max(error,abs(v(0,1,1)-expected))
    end if
    if(mode==2) call replay_prepare(2._real64) ! deliberate out-of-range request
    call replay_finalize()
  end do
  call MPI_ALLREDUCE(error,global_error,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
  if(global_error>8.e-5_real64) then
    print*, 'FAIL replay error ',global_error
    call MPI_ABORT(MPI_COMM_WORLD,2,ierr)
  end if
  if(rank==0) print*, 'PASS replay ',b,readers,mode,global_error
  !$acc exit data delete(u,v,w,rhsu,rhsv,rhsw)
#if !defined(_OPENACC)
  if(mode==0) then
    do j=1,3
      call MPI_TYPE_FREE(halo(j,1),ierr)
    end do
  end if
#endif
  call MPI_FINALIZE(ierr)
contains
  subroutine source_square(t,result)
    real(real64),intent(in) :: t
    real(real64),intent(out) :: result
    integer :: i
    i=1
    do while(i<8)
      if(times(i+1)>t) exit
      i=i+1
    end do
    fraction=(t-times(i))/(times(i+1)-times(i))
    result=(1-fraction)*times(i)**2+fraction*times(i+1)**2
  end subroutine
end program
'''

with tempfile.TemporaryDirectory(prefix='mn5-netcdf-') as tmp:
    root = Path(tmp)
    inlet = root/'inlets'
    fixtures(inlet)
    (root/'driver.f90').write_text(DRIVER)
    (root/'common.f90').write_text('module mod_common_mpi\ninteger :: ierr,myid,halo(3,1)\nend module\n')
    fflags = shlex.split(subprocess.check_output(['nf-config','--fflags'],text=True))
    libs = shlex.split(subprocess.check_output(['nf-config','--flibs'],text=True))
    env = dict(os.environ, OMPI_ALLOW_RUN_AS_ROOT='1', OMPI_ALLOW_RUN_AS_ROOT_CONFIRM='1', OMP_NUM_THREADS='1', ACC_DEVICE_TYPE='host')
    subprocess.run(['cc','-std=c11','-pthread','-c',str(SRC/'inlet_async.c'),'-o','inlet_async.o'],cwd=root,check=True)
    for acc in ([], ['-fopenacc']):
        dependencies = []
        if not acc:
            dependencies = [str(root/'common.f90'),str(SRC/'param.f90'),str(SRC/'bound.f90')]
        subprocess.run(['mpifort','-cpp','-ffree-line-length-none','-fcheck=all','-g','-O0',*acc,*fflags,
                        str(SRC/'types.f90'),str(SRC/'inlet_replay.f90'),*dependencies,str(root/'driver.f90'),'inlet_async.o','-pthread',*libs,'-o','check'],cwd=root,check=True)
        for block,readers,mode in [(2,1,0),(3,2,0),(4,4,0),(1000,2,0),(3,2,1)]:
            subprocess.run(['mpiexec','-n','4','./check',str(inlet),str(block),str(readers),str(mode)],cwd=root,env=env,check=True,timeout=60)
    for problem,message in [(None,'outside available'),('mismatched_times','time axes differ'),
                            ('nonmonotonic','increase strictly'),('missing_values','missing velocity'),
                            ('late_missing_values','missing velocity')]:
        fixtures(inlet,problem)
        result = subprocess.run(['mpiexec','-n','4','./check',str(inlet),'3','2','2'],cwd=root,env=env,text=True,capture_output=True,timeout=30)
        assert result.returncode and message in result.stdout+result.stderr, result.stdout+result.stderr
    print('PASS invalid files and time requests')
