#!/usr/bin/env python3
"""Real IBM kernels: MPI partitions, stretched Z, affine reconstruction, OpenACC host.
Configuration alone is stubbed; types.f90 and ibm.f90 are compiled unchanged.
"""
from pathlib import Path
import os
import subprocess
import tempfile
import numpy as np

SRC=Path(__file__).resolve().parents[1]
SUPPORT='''module mod_param
use mod_types
logical :: is_ibm=.true.
real(rp) :: ibm_origin(3)=[1.7_rp,1.1_rp,0._rp],ibm_size(3)=[.75_rp,.8_rp,1.1_rp]
integer, parameter :: nh_v=1,nh_g=1
character(len=*), parameter :: datadir='data/'
end module
'''
DRIVER='''program test_ibm
use mpi
use mod_types
use mod_param
use mod_ibm
implicit none
integer :: rank,np,status,mode,grid,lo(3),hi(3),n(3),ng(3),i,j,k,gi,gj,gk,checked,total_checked
real(rp) :: l(3),x(0:33),xf(0:33),y(0:25),yf(0:25),z(0:21),zf(0:21),solid,residual,tol,expected
real(rp), allocatable :: u(:,:,:),v(:,:,:),w(:,:,:),whole(:,:,:,:)
character(100) :: arg
call MPI_INIT(status)
call init_types_mpi(status)
call MPI_COMM_RANK(MPI_COMM_WORLD,rank,status)
call MPI_COMM_SIZE(MPI_COMM_WORLD,np,status)
call get_command_argument(1,arg);read(arg,*) mode
call get_command_argument(2,arg);read(arg,*) grid
ng=[32,24,20];l=[4._rp,3._rp,2._rp];lo=1;hi=ng
if(np>1) then
 select case(mode)
 case(1)
 lo(2)=1+rank*ng(2)/np;hi(2)=(rank+1)*ng(2)/np
 case(2)
 lo(2)=1+mod(rank,2)*ng(2)/2;hi(2)=(mod(rank,2)+1)*ng(2)/2
 lo(3)=1+(rank/2)*ng(3)/2;hi(3)=(rank/2+1)*ng(3)/2
 case(3)
 lo(1)=1+(rank/2)*ng(1)/2;hi(1)=(rank/2+1)*ng(1)/2
 lo(2)=1+mod(rank,2)*ng(2)/2;hi(2)=(mod(rank,2)+1)*ng(2)/2
 end select
end if
n=hi-lo+1;tol=1000*epsilon(1._rp)
do i=0,33
 x(i)=(i-.5_rp)*l(1)/ng(1);xf(i)=i*l(1)/ng(1)
end do
do j=0,25
 y(j)=(j-.5_rp)*l(2)/ng(2);yf(j)=j*l(2)/ng(2)
end do
do k=0,21
 zf(k)=k*l(3)/ng(3)
 if(grid==2) zf(k)=l(3)*(real(k,rp)/ng(3))**1.3_rp
end do
z(1:20)=.5_rp*(zf(0:19)+zf(1:20));z(0)=-z(1);z(21)=2*l(3)-z(20)
allocate(u(0:n(1)+1,0:n(2)+1,0:n(3)+1),v(0:n(1)+1,0:n(2)+1,0:n(3)+1))
allocate(w,mold=u);allocate(whole(ng(1),ng(2),ng(3),3));whole=0
 do k=0,n(3)+1
 do j=0,n(2)+1
 do i=0,n(1)+1
 gi=lo(1)+i-1;gj=lo(2)+j-1;gk=lo(3)+k-1
 u(i,j,k)=xf(gi)-ibm_origin(1)
 v(i,j,k)=yf(gj)-ibm_origin(2)
 w(i,j,k)=zf(gk)-ibm_size(3)
 end do
 end do
 end do
!$acc enter data copyin(u,v,w)
call ibm_init(MPI_COMM_WORLD,ng,lo,hi,l,x,xf,y,yf,z,zf)
call ibm_apply(n,1,u,v,w)
!$acc wait(1)
call ibm_diagnostics(1,u,v,w,solid,residual)
if(solid>tol.or.residual>tol) error stop 'IBM no-slip/reconstruction residual before projection'
!$acc update self(u,v,w)
checked=0
 do k=1,n(3)
 do j=1,n(2)
 do i=1,n(1)
 gi=lo(1)+i-1;gj=lo(2)+j-1;gk=lo(3)+k-1
 ! Exact affine field on the left face, away from edges/corners.
 if(xf(gi)<ibm_origin(1).and.xf(gi+1)>=ibm_origin(1).and. &
 y(gj)>ibm_origin(2)+.26_rp.and.y(gj)<ibm_origin(2)+ibm_size(2)-.26_rp.and. &
 z(gk)>.21_rp.and.z(gk)<.39_rp) then
 expected=xf(gi)-ibm_origin(1)
 if(abs(u(i,j,k)-expected)>tol) error stop 'affine reconstruction at physical wall location'
 checked=checked+1
 end if
 ! The outer streamwise region must remain exactly untouched.
 if(xf(gi)<1._rp.or.xf(gi)>3._rp) then
 if(u(i,j,k)/=xf(gi)-ibm_origin(1)) error stop 'modified regular fluid donor'
 end if
 whole(gi,gj,gk,:)=[u(i,j,k),v(i,j,k),w(i,j,k)]
 end do
 end do
 end do
call MPI_ALLREDUCE(checked,total_checked,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,status)
if(total_checked==0) error stop 'manufactured test did not exercise left face'
call MPI_ALLREDUCE(MPI_IN_PLACE,whole,size(whole),MPI_REAL_RP,MPI_SUM,MPI_COMM_WORLD,status)
if(rank==0) then
 open(unit=30,file='field.bin',access='stream',form='unformatted',status='replace')
 write(30) whole
 close(30)
end if
!$acc exit data delete(u,v,w)
call ibm_finalize()
call MPI_FINALIZE(status)
end program
'''
ENV=dict(os.environ,OMP_NUM_THREADS='1',OMPI_MCA_rmaps_base_oversubscribe='1',ACC_DEVICE_TYPE='host')
with tempfile.TemporaryDirectory(prefix='cans-ibm-unit-') as tmp:
    root=Path(tmp)
    for precision in ('double','single'):
        reference={}
        for acc in (False,True):
            case=root/f'{precision}-{acc}';case.mkdir()
            (case/'data').mkdir()
            (case/'support.f90').write_text(SUPPORT);(case/'check.f90').write_text(DRIVER)
            flags=['-cpp','-ffree-line-length-none','-fcheck=all','-g','-O1']
            if acc:flags+=['-fopenacc']
            if precision=='single':flags+=['-D_SINGLE_PRECISION']
            for path in (SRC/'types.f90',case/'support.f90',SRC/'ibm.f90',case/'check.f90'):
                subprocess.run(['mpifort',*flags,'-c',str(path)],cwd=case,check=True)
            subprocess.run(['mpifort',*flags,*map(str,case.glob('*.o')),'-o','check'],cwd=case,check=True)
            for grid in (1,2):
                for ranks,mode in ((1,1),(4,1),(4,2),(4,3)):
                    r=subprocess.run(['mpiexec','-n',str(ranks),'./check',str(mode),str(grid)],cwd=case,env=ENV,
                                     capture_output=True,text=True,timeout=60)
                    assert r.returncode==0,r.stdout+r.stderr
                    data=np.fromfile(case/'field.bin',dtype='=f8' if precision=='double' else '=f4')
                    if grid not in reference:reference[grid]=data
                    np.testing.assert_array_equal(data,reference[grid])
            print('PASS affine IBM, unchanged donors, solid zero, decomposition and stretched grid:',precision,'OpenACC host' if acc else 'CPU')
