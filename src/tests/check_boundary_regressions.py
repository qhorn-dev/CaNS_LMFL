#!/usr/bin/env python3
"""CPU/MPI regression checks; requires mpifort, mpiexec and Python 3.

Builds the real boundary/RK/momentum/scalar routines. Lightweight stubs isolate
decomposition metadata and implicit-solver types; protected is removed from a temporary
parameter-module copy to set the test configuration without an input deck.
"""
from pathlib import Path
import os
import shlex
import subprocess
import tempfile

SRC = Path(__file__).resolve().parents[1]

def run(args, cwd, **kwargs):
    return subprocess.run(args, cwd=cwd, check=True, text=True, **kwargs)

with tempfile.TemporaryDirectory(prefix='mn5-regression-') as tmp:
    root = Path(tmp)
    (root / 'data').mkdir()
    (root / 'param.f90').write_text((SRC / 'param.f90').read_text().replace(', protected', '').replace(',protected', ''))
    (root / 'support.f90').write_text('''module mod_common_mpi
      integer :: myid,ierr,halo(3,1)
      end module
      module mod_solve_helmholtz
      use mod_types
      type rhs_bound
        real(rp), allocatable :: x(:,:,:),y(:,:,:),z(:,:,:)
      end type
      end module
''')
    output = (SRC / 'output.f90').read_text()
    alias = output[output.index('  subroutine gen_alias('):output.index('  end subroutine gen_alias') + len('  end subroutine gen_alias')]
    (root / 'alias.f90').write_text('module test_alias\nuse mod_posix\ncontains\n' + alias + '\nend module\n')
    (root / 'check.f90').write_text('''program check
      use mpi
      use mod_types
      use mod_common_mpi
      use mod_param, only: is_fringe,fringe_frac,at,restart,is_impdiff,is_fast_mom_kernels, &
                           is_boussinesq_buoyancy
      use mod_bound, only: init_advective_outflow,bounduvw
      use mod_rk
      use test_alias
      implicit none
      integer :: ng(3),n(3),lo(3),i,j,k,rank,nproc,mode,stage,ig,jg,kg,step,slot
      integer :: nb(0:1,3)
      logical :: edges(0:1,3),forced(3)
      real(rp), allocatable :: u(:,:,:),v(:,:,:),w(:,:,:),p(:,:,:),du(:,:,:),dv(:,:,:),dw(:,:,:)
      real(rp), allocatable :: dz(:),zc(:),original(:,:,:)
      real(rp) :: f(3),expected,mean,lambda,xi,err,global_err,shift
      real(rp) :: phi(2),oldphi(2),alpha(2),oldalpha(2)
      character(20) :: arg,name
      character :: cbc(0:1,3,3)
      call MPI_INIT(ierr)
      call MPI_COMM_RANK(MPI_COMM_WORLD,myid,ierr)
      call MPI_COMM_SIZE(MPI_COMM_WORLD,nproc,ierr)
      call get_command_argument(1,arg)
      read(arg,*) mode
      ng = [8,7,4]; n=ng; lo=1
      select case(mode)
      case(1,4) ! X slabs; some ranks do not intersect the fringe
        n(1)=ng(1)/nproc; lo(1)=1+myid*n(1)
      case(2) ! Y slabs with unequal numbers of points
        lo(2)=1+myid*ng(2)/nproc; n(2)=(myid+1)*ng(2)/nproc-lo(2)+1
      case(3) ! Y/Z pencils
        rank=mod(myid,2)
        lo(2)=1+rank*ng(2)/2; n(2)=(rank+1)*ng(2)/2-lo(2)+1
        n(3)=ng(3)/2; lo(3)=1+(myid/2)*n(3)
      case(5) ! X/Y pencils
        n(1)=ng(1)/2; lo(1)=1+(myid/2)*n(1)
        rank=mod(myid,2)
        lo(2)=1+rank*ng(2)/2; n(2)=(rank+1)*ng(2)/2-lo(2)+1
      end select
      allocate(u(0:n(1)+1,0:n(2)+1,0:n(3)+1),v(0:n(1)+1,0:n(2)+1,0:n(3)+1))
      allocate(w,mold=u); allocate(p,mold=u); allocate(original,mold=u)
      allocate(du(n(1),n(2),n(3)),dv(n(1),n(2),n(3)),dw(n(1),n(2),n(3)))
      allocate(dz(0:n(3)+1),zc(0:n(3)+1)); dz=1; zc=0.175_rp
      forced=.false.; edges=.false.; cbc='N'; nb=MPI_PROC_NULL; halo=MPI_REAL_RP
      is_fringe=.true.; fringe_frac=0.625_rp
      if(mode==4) fringe_frac=1._rp ! no division by zero for a one-cell fringe
      at=0; restart=.false.; is_impdiff=.false.; is_fast_mom_kernels=.false.
      is_boussinesq_buoyancy=.false.; v=0; w=0; p=0
      err=0
      do stage=1,2
        shift=real(stage-1,rp)*2
        do k=0,n(3)+1
          do j=0,n(2)+1
            do i=0,n(1)+1
              u(i,j,k)=real(i+lo(1)-1,rp)+3*real(j+lo(2)-1,rp)+7*real(k+lo(3)-1,rp)+shift
            end do
          end do
        end do
        original=u
        step=1
        if(stage==2) step=100
        ! Zero spatial derivatives isolate the fringe contribution in du.
        call rk([1._rp,0._rp],n,1,1,1,[0._rp,0._rp,0._rp],0*dz,0*dz,dz,dz,0._rp,0._rp,p, &
                forced,[0._rp,0._rp,0._rp],[0._rp,0._rp,0._rp],[0._rp,0._rp,0._rp],0._rp, &
                dudtrko=du,dvdtrko=dv,dwdtrko=dw,u=u,v=v,w=w,f=f,istep=step,lo=lo,ng=ng)
        do k=1,n(3)
          do j=1,n(2)
            do i=1,n(1)
              ig=i+lo(1)-1; kg=k+lo(3)-1
              expected=0
              if(ig>=int(fringe_frac*ng(1))) then
                mean=real(ig,rp)+3*real(ng(2)+1,rp)/2+7*real(kg,rp)+0.1_rp*shift
                xi=real(ig-int(fringe_frac*ng(1)),rp)/real(max(1,ng(1)-int(fringe_frac*ng(1))),rp)-1
                lambda=0.5_rp*(1+tanh(2*xi))
                expected=lambda*(mean-original(i,j,k))
              end if
              err=max(err,abs(du(i,j,k)-expected))
            end do
          end do
        end do
      end do
      ! Load once, then verify the unscaled velocity and global Z indexing.
      call init_advective_outflow(ng(3))
      u=0; v=0; w=0; edges(1,1)=lo(1)+n(1)-1==ng(1)
      u(n(1),:,:)=1
      cbc(1,1,1)='A'
      call bounduvw(cbc,n,1,1,reshape([(0._rp,i=1,18)],[2,3,3]),nb,edges, &
                    [1._rp,1._rp,1._rp],dz,dz,u,v,w,.false.,istep=1,rkpar=[1._rp,0._rp],dt=0.1_rp,visc=0._rp,lo=lo,ng=ng,zc=zc)
      if(edges(1,1)) then
        do k=1,n(3)
          expected=1-0.1_rp*(0.5_rp+0.1_rp*real(k+lo(3)-1,rp))
          err=max(err,maxval(abs(u(n(1),1:n(2),k)-expected)))
        end do
      end if
      ! Generate real tripping states, rotate checkpoints, then replay a saved state.
      at=1; is_fringe=.false.; u=0; v=0; w=0
      oldphi=0; oldalpha=0
      do stage=0,3
        call rk([1._rp,0._rp],n,1,1,1,[1._rp,1._rp,1._rp],dz,dz,dz,dz,0._rp,0._rp,p, &
                forced,[0._rp,0._rp,0._rp],[0._rp,0._rp,0._rp],[0._rp,0._rp,0._rp],0._rp, &
                dudtrko=du,dvdtrko=dv,dwdtrko=dw,u=u,v=v,w=w,f=f,istep=stage, &
                time=1.5_rp*stage,lo=lo,ng=ng,Ly=1.3_rp,zc=zc)
        if(myid==0) then
          err=max(err,maxval(abs(trip_phi_old-oldphi)),maxval(abs(trip_alpha_old-oldalpha)))
          oldphi=trip_phi; oldalpha=trip_alpha
          slot=1+mod(stage,2)
          write(name,'(a,i4.4,a)') 'trip_',slot,'.dat'
          call save_trip_checkpoint('data/'//trim(name))
          call gen_alias(myid,'data/',trim(name),'trip_save.dat')
          call read_trip_coeffs('data/trip_save.dat',phi,oldphi,alpha,oldalpha)
          err=max(err,maxval(abs(phi-trip_phi)),maxval(abs(oldphi-trip_phi_old)), &
                      maxval(abs(alpha-trip_alpha)),maxval(abs(oldalpha-trip_alpha_old)))
          oldphi=phi; oldalpha=alpha
        end if
      end do
      original(1:n(1),1:n(2),1:n(3))=dw
      call MPI_BARRIER(MPI_COMM_WORLD,ierr)
      restart=.true.
      call rk([1._rp,0._rp],n,1,1,1,[1._rp,1._rp,1._rp],dz,dz,dz,dz,0._rp,0._rp,p, &
              forced,[0._rp,0._rp,0._rp],[0._rp,0._rp,0._rp],[0._rp,0._rp,0._rp],0._rp, &
              dudtrko=du,dvdtrko=dv,dwdtrko=dw,u=u,v=v,w=w,f=f,istep=3, &
              time=4.5_rp,lo=lo,ng=ng,Ly=1.3_rp,zc=zc)
      err=max(err,maxval(abs(dw-original(1:n(1),1:n(2),1:n(3)))))
      if(myid==0) call save_trip_checkpoint('data/trip_save.dat')
      call MPI_ALLREDUCE(err,global_err,1,MPI_REAL_RP,MPI_MAX,MPI_COMM_WORLD,ierr)
      if(global_err>1.e-12_rp) then
        print*, 'FAIL mode ',mode,' error ',global_err
        call MPI_ABORT(MPI_COMM_WORLD,1,ierr)
      end if
      if(myid==0) print*, 'PASS mode ',mode
      call MPI_FINALIZE(ierr)
      end program
''')
    flags = ['-cpp', '-ffree-line-length-none', '-fcheck=all', '-g', '-O0']
    sources = [SRC/'types.f90', SRC/'posix.f90', root/'support.f90', root/'param.f90', SRC/'utils.f90', SRC/'mom.f90', SRC/'scal.f90', SRC/'inlet_replay.f90', SRC/'bound.f90', SRC/'rk.f90', root/'alias.f90', root/'check.f90']
    ncflags = shlex.split(subprocess.check_output(['nf-config','--fflags'], text=True))
    nclibs = shlex.split(subprocess.check_output(['nf-config','--flibs'], text=True))
    run(['cc','-std=c11','-pthread','-c',str(SRC/'inlet_async.c'),'-o','inlet_async.o'], root)
    run(['mpifort', *flags, *ncflags, *map(str, sources), 'inlet_async.o', '-pthread', *nclibs, '-o', 'check'], root)
    (root/'data/u_adv').write_text('0.6\n0.7\n0.8\n0.9\n')
    env = dict(os.environ, OMPI_ALLOW_RUN_AS_ROOT='1', OMPI_ALLOW_RUN_AS_ROOT_CONFIRM='1', OMP_NUM_THREADS='1')
    for mode in range(1,6):
        run(['mpiexec', '-n', '4', './check', str(mode)], root, env=env)
        assert not (root/'data/trip_save.dat').is_symlink()
        assert (root/'data/trip_0001.dat').exists()
        assert (root/'data/trip_0002.dat').exists()
    for contents, message in [
        ('0.6\n', 'invalid/missing value'),
        ('0.6\n0.7\n0.8\n0.9\n1.0\n', 'must contain exactly'),
        ('NaN\n0.7\n0.8\n0.9\n', 'non-finite velocity'),
    ]:
        (root/'data/u_adv').write_text(contents)
        result = subprocess.run(['mpiexec', '-n', '2', './check', '1'], cwd=root,
                                env=env, text=True, capture_output=True, timeout=30)
        assert result.returncode != 0 and message in result.stdout, result.stdout + result.stderr
    print('PASS invalid advection profiles')
