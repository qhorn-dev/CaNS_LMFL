#!/usr/bin/env python3
"""Verify real MPI inlet files byte for byte on uneven/reordered/subcommunicators."""
from pathlib import Path
import os
import struct
import subprocess
import tempfile
import numpy as np

SRC=Path(__file__).resolve().parents[1]
DRIVER='''program check
  use mpi
  use iso_fortran_env, only: real32
  use mod_plan, only: write_plan_file_mpi
  implicit none
  integer :: ierr,rank,comm,r,nproc,mode,color,key,ny,nz,ly,lz,j,k,t,c,status
  character(16) :: arg
  real(real32),allocatable :: fields(:,:,:,:)
  real(real32) :: checksum
  call MPI_INIT(ierr)
  call MPI_COMM_RANK(MPI_COMM_WORLD,rank,ierr)
  call get_command_argument(1,arg);read(arg,*) mode
  color=1
  if(mode==5.and.rank>=2) color=MPI_UNDEFINED
  if(mode==6.and.rank/=2) color=MPI_UNDEFINED
  key=rank
  if(mode==3.or.mode==4) key=-rank
  call MPI_COMM_SPLIT(MPI_COMM_WORLD,color,key,comm,ierr)
  if(comm/=MPI_COMM_NULL) then
    call MPI_COMM_RANK(comm,r,ierr)
    call MPI_COMM_SIZE(comm,nproc,ierr)
    ly=1;lz=1;ny=7;nz=5
    select case(mode)
    case(0,4,5,7)
      ly=1+r*7/nproc;ny=(r+1)*7/nproc-ly+1
    case(1)
      lz=1+r*5/nproc;nz=(r+1)*5/nproc-lz+1
    case(2,3)
      j=mod(r,2);k=r/2
      ly=1+j*7/2;ny=(j+1)*7/2-ly+1
      lz=1+k*5/2;nz=(k+1)*5/2-lz+1
    end select
    allocate(fields(nz,3,ny,5))
    do c=1,5
      do t=1,3
        do k=1,nz
          do j=1,ny
            fields(k,t,j,c)=real(j+ly-1+100*(k+lz-1)+1000*t+10000*c,real32)
          end do
        end do
      end do
    end do
    checksum=sum(fields)
    if(mode==7.and.r==0) ly=0
    call write_plan_file_mpi(comm,3,3,2,7,5,ly,lz,ny,nz,fields,status)
    if(mode==7) then
      if(status/=-3) call MPI_ABORT(MPI_COMM_WORLD,1,ierr)
    else
      if(status/=MPI_SUCCESS) call MPI_ABORT(MPI_COMM_WORLD,2,ierr)
    end if
    if(sum(fields)/=checksum) call MPI_ABORT(MPI_COMM_WORLD,3,ierr)
    call MPI_COMM_FREE(comm,ierr)
  end if
  call MPI_FINALIZE(ierr)
end program
'''
with tempfile.TemporaryDirectory(prefix='cans-record-') as tmp:
    root=Path(tmp)
    (root/'check.f90').write_text(DRIVER)
    subprocess.run(['mpifort','-fcheck=all','-O0','-g',str(SRC/'plan.f90'),'check.f90','-o','check'],cwd=root,check=True)
    env=dict(os.environ,OMPI_MCA_rmaps_base_oversubscribe='1',OMP_NUM_THREADS='1')
    expected=np.empty((5,7,3,5),dtype='=f4')
    for c in range(5):
        for j in range(7):
            for t in range(3):
                expected[c,j,t,:]=j+1+100*np.arange(1,6)+1000*(t+1)+10000*(c+1)
    reference=struct.pack('=8s6i',b'CANSINL2',7,5,3,2,1,3)+expected.tobytes()
    for mode in range(8):
        path=root/'it1_3_2.bin'
        path.write_bytes(b'x'*(len(reference)+1024))
        subprocess.run(['mpiexec','-n','4','./check',str(mode)],cwd=root,env=env,check=True,timeout=30)
        if mode==7:
            assert path.read_bytes()==b'x'*(len(reference)+1024)
        else:
            assert path.read_bytes()==reference, mode
        print('PASS inlet record MPI layout/error mode',mode)
print('PASS inlet record contents, truncation, input preservation and collective validation')
