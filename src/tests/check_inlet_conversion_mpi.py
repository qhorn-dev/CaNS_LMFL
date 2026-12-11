#!/usr/bin/env python3
"""Real MPI writer -> Python conversion -> real Fortran NetCDF replay.

Requires mpifort, mpiexec, nf-config, cc, numpy and netCDF4.
Run: python3 tests/check_inlet_conversion_mpi.py
"""
from pathlib import Path
import os
import shlex
import subprocess
import sys
import tempfile

SRC = Path(__file__).resolve().parents[1]
DRIVER = '''program check_conversion
  use mpi
  use iso_fortran_env, only: real32,real64
  use mod_plan, only: write_plan_file_mpi
  use mod_inlet_replay
  implicit none
  integer :: ierr,rank,nproc,provided,ly,ny,j,k,it,c,b,status,q,ng(3),lo(3),n(3)
  real(real32),allocatable :: fields(:,:,:,:),u0(:,:),v0(:,:),w0(:,:)
  real(real64) :: t,x,expected,error,global_error
  character(1024) :: action,directory
  character(64) :: variables(3)
  call MPI_INIT_THREAD(MPI_THREAD_FUNNELED,provided,ierr)
  call MPI_COMM_RANK(MPI_COMM_WORLD,rank,ierr)
  call MPI_COMM_SIZE(MPI_COMM_WORLD,nproc,ierr)
  call get_command_argument(1,action)
  call get_command_argument(2,directory)
  ly=rank*7/nproc+1;ny=(rank+1)*7/nproc-ly+1
  if(trim(action)=='write') then
    allocate(fields(5,3,ny,5))
    do b=0,1
      do c=1,5
        do it=1,3
          do k=1,5
            do j=1,ny
              fields(k,it,j,c)=real(10000*c+100*(ly+j-1)+2*k+3*b+it,real32)
            end do
          end do
        end do
      end do
      call write_plan_file_mpi(MPI_COMM_WORLD,3*(b+1),3,7,7,5,ly,1,ny,5, &
        fields,status)
      if(status/=MPI_SUCCESS) call MPI_ABORT(MPI_COMM_WORLD,1,ierr)
    end do
  else
    ng=[1,7,5];lo=[1,ly,1];n=[1,ny,5]
    variables=[character(64)::'u','v','w']
    allocate(u0(ny,5),v0(ny,5),w0(ny,5))
    call replay_init(trim(directory),2,2,stamp(2),ng,lo,n,.true.,variables,'time','y','z')
    error=0
    do q=0,6
      x=2._real64+.5_real64*q
      it=int(x)
      if(mod(q,2)==0) then
        t=stamp(it)
      else
        t=.5_real64*(stamp(it)+stamp(it+1))
      end if
      call replay_prepare(t-stamp(2))
      call replay_initial_planes(ng,lo,n,u0,v0,w0)
      do k=1,5
        do j=1,ny
          expected=100*(ly+j-1)+2*k+x
          error=max(error,abs(real(u0(j,k),real64)-(10000+expected)))
          error=max(error,abs(real(v0(j,k),real64)-(30000+expected)))
          error=max(error,abs(real(w0(j,k),real64)-(40000+expected)))
        end do
      end do
    end do
    call replay_finalize()
    call MPI_ALLREDUCE(error,global_error,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
    if(global_error>1.e-5_real64) call MPI_ABORT(MPI_COMM_WORLD,2,ierr)
    if(rank==0) print*, 'PASS MPI writer -> converter -> Fortran replay; error = ',global_error
  end if
  call MPI_FINALIZE(ierr)
contains
  real(real64) function stamp(i)
    integer,intent(in) :: i
    stamp=16495._real64+.07_real64*i+.01_real64*i*i
  end function
end program
'''


def main():
    with tempfile.TemporaryDirectory(prefix="cans-conversion-mpi-") as temporary:
        root = Path(temporary)
        (root / "driver.f90").write_text(DRIVER)
        flags = shlex.split(subprocess.check_output(["nf-config", "--fflags"], text=True))
        libs = shlex.split(subprocess.check_output(["nf-config", "--flibs"], text=True))
        subprocess.run(["cc", "-std=c11", "-pthread", "-c", str(SRC / "inlet_async.c"),
                        "-o", "inlet_async.o"], cwd=root, check=True)
        subprocess.run(["mpifort", "-cpp", "-ffree-line-length-none", "-fcheck=all", "-O0", "-g",
                        *flags, str(SRC / "types.f90"), str(SRC / "plan.f90"),
                        str(SRC / "inlet_replay.f90"), "driver.f90", "inlet_async.o", "-pthread",
                        *libs, "-o", "check"], cwd=root, check=True)
        env = dict(os.environ, OMPI_ALLOW_RUN_AS_ROOT="1", OMPI_ALLOW_RUN_AS_ROOT_CONFIRM="1",
                   OMPI_MCA_rmaps_base_oversubscribe="1", OMP_NUM_THREADS="1")
        subprocess.run(["mpiexec", "-n", "4", "./check", "write"],
                       cwd=root, env=env, check=True, timeout=60)
        log = root / "output"
        log.write_text("".join(f" Time step # {i} Time = {16495 + .07*i + .01*i*i:.17g}\n"
                               for i in range(1, 7)))
        destination = root / "inlets_nc"
        subprocess.run([sys.executable, str(SRC / "tools" / "binary_inlets_to_netcdf.py"), str(log),
                        "--input-dir", str(root), "--output-dir", str(destination),
                        "--first", "2", "--last", "5"], cwd=root, check=True, timeout=60)
        subprocess.run(["mpiexec", "-n", "4", "./check", "read", str(destination)],
                       cwd=root, env=env, check=True, timeout=60)


if __name__ == "__main__":
    main()
