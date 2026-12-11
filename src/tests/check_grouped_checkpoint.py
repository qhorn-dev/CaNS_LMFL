#!/usr/bin/env python3
"""Exercise the checkpoint block from main.f90 with real MPI-IO on four ranks.

Only solver configuration and scalar types are stubbed; load.f90, POSIX helpers,
file aliases and the save block are taken directly from the source tree.
"""
from pathlib import Path
import os
import struct
import subprocess
import tempfile

SRC = Path(__file__).resolve().parents[1]
main = (SRC/'main.f90').read_text()
save = main[main.index('    if((isave > 0.or.tsave > 0.)'):main.index('      !---------------- TRIPPING ----------------')]
output = (SRC/'output.f90').read_text()
alias = output[output.index('  subroutine gen_alias('):output.index('  end subroutine gen_alias')+len('  end subroutine gen_alias')]
with tempfile.TemporaryDirectory(prefix='cans-checkpoint-') as tmp:
    root = Path(tmp)
    (root/'data').mkdir()
    (root/'support.f90').write_text('''module mod_common_mpi
integer :: myid,ierr
end module
module mod_param
logical :: is_simple_writing=.false.
end module
module mod_scal
use mod_types
 type scalar
 real(rp), allocatable :: val(:,:,:)
 end type
end module
''')
    (root/'alias.f90').write_text('module test_alias\nuse mod_posix\ncontains\n'+alias+'\nend module\n')
    (root/'check.f90').write_text('''program check
use mpi
use mod_types
use mod_common_mpi
use mod_param
use mod_scal
use mod_load
use mod_posix
use test_alias
implicit none
integer :: ng(3),lo(3),hi(3),n(3),nh_v=1,nh_p=2,nh_s=1,nh_g=1,nscal=1
integer :: istep,isave=2,nsaves_max,savecounter,iscal,istat,mode,i,j,k,pass
logical :: kill=.false.,is_done=.false.,is_overwrite_save,is_save_tmp
real(rp) :: tsave=0,time_start=0,time,var(3)
real(rp), allocatable :: u(:,:,:),v(:,:,:),w(:,:,:),p(:,:,:),expected(:,:,:)
real(rp) :: xc_g(0:9),yc_g(0:11),zc_g(0:13)
type(scalar) :: scalars(1)
character(len=100) :: filename,fname_save
character(len=7) :: fldnum
character(len=4) :: chkptnum
character(len=*), parameter :: datadir='data/',io_ext='.bin'
call MPI_INIT(ierr)
call init_types_mpi(ierr)
call MPI_COMM_RANK(MPI_COMM_WORLD,myid,ierr)
ng=[8,10,12];lo=[1,1+myid*10/4,1];hi=[8,(myid+1)*10/4,12];n=hi-lo+1
allocate(u(0:n(1)+1,0:n(2)+1,0:n(3)+1),v(0:n(1)+1,0:n(2)+1,0:n(3)+1))
allocate(w,mold=u); allocate(expected,mold=u)
allocate(p(-1:n(1)+2,-1:n(2)+2,-1:n(3)+2))
allocate(scalars(1)%val(0:n(1)+1,0:n(2)+1,0:n(3)+1))
expected=-999
 do k=1,n(3)
 do j=1,n(2)
 do i=1,n(1)
 expected(i,j,k)=real(i+10*(j+lo(2)-1)+100*k,rp)
 end do
 end do
 end do
 do mode=1,3
 is_overwrite_save=mode/=1;nsaves_max=0;savecounter=0
 if(mode==3) nsaves_max=2
 do pass=1,3
 is_simple_writing=mod(pass,2)==0
 u=expected;v=2*expected;w=3*expected;p=-999
 p(1:n(1),1:n(2),1:n(3))=4*expected(1:n(1),1:n(2),1:n(3))
 scalars(1)%val=5*expected
 istep=2*pass;time=real(istep,rp)/8
 write(fldnum,'(i7.7)') istep
'''+save+'''    end if
 call MPI_BARRIER(MPI_COMM_WORLD,ierr)
 u=0;v=0;w=0;p=0;scalars(1)%val=0;time=0;istep=0
 call load_all('r','data/fld.bin',MPI_COMM_WORLD,ng,nh_v,nh_p,nh_s,nh_g, &
 lo,hi,nscal,u,v,w,p,scalars,time,istep)
 if(istep/=2*pass.or.time/=real(istep,rp)/8) error stop 'metadata'
 if(any(u(1:n(1),1:n(2),1:n(3))/=expected(1:n(1),1:n(2),1:n(3)))) error stop 'u'
 if(any(v(1:n(1),1:n(2),1:n(3))/=2*expected(1:n(1),1:n(2),1:n(3)))) error stop 'v'
 if(any(w(1:n(1),1:n(2),1:n(3))/=3*expected(1:n(1),1:n(2),1:n(3)))) error stop 'w'
 if(any(p(1:n(1),1:n(2),1:n(3))/=4*expected(1:n(1),1:n(2),1:n(3)))) error stop 'p'
 if(any(scalars(1)%val(1:n(1),1:n(2),1:n(3))/=5*expected(1:n(1),1:n(2),1:n(3)))) error stop 'scalar'
 end do
 end do
 call MPI_FINALIZE(ierr)
contains
 logical function is_output_due(step,interval,period,start,t)
 integer :: step,interval
 real(rp) :: period,start,t
 is_output_due=mod(step,max(interval,1))==0
 end function
 subroutine out0d(path,count,values)
 character(len=*) :: path
 integer :: count
 real(rp) :: values(count)
 end subroutine
end program
''')
    flags=['-cpp','-ffree-line-length-none','-fcheck=all','-g']
    for path in [SRC/'types.f90',SRC/'posix.f90',root/'support.f90',SRC/'utils.f90',SRC/'load.f90',root/'alias.f90',root/'check.f90']:
        subprocess.run(['mpifort',*flags,'-c',str(path)],cwd=root,check=True)
    subprocess.run(['mpifort','-o','check',*[str(p) for p in root.glob('*.o')]],cwd=root,check=True)
    env=dict(os.environ,OMPI_MCA_rmaps_base_oversubscribe='1',OMP_NUM_THREADS='1')
    subprocess.run(['mpiexec','-n','4','./check'],cwd=root,env=env,check=True,timeout=60)
    assert not list((root/'data').glob('*.tmp.bin'))
    assert not list((root/'data').glob('fld_*_u.bin'))
    for step,precision in [(2,'d'),(4,'f'),(6,'d')]:
        raw=(root/'data'/f'fld_{step:07d}.bin').read_bytes()
        assert len(raw)==8*10*12*5*struct.calcsize(precision)+16
        expected=[c*(i+10*j+100*k) for c in range(1,6) for k in range(1,13) for j in range(1,11) for i in range(1,9)]
        assert list(struct.unpack('='+precision*len(expected),raw[:-16]))==expected
        assert struct.unpack('=2d',raw[-16:])==(step/8,step)
    assert (root/'data/fld.bin').is_symlink()
print('PASS grouped checkpoints: exact legacy bytes, both precisions, scalar, restart, overwrite and rotation')
