! SPDX-License-Identifier: MIT
!
! Fixed-box, sharp-interface direct forcing following Yang & Balaras,
! JCP 215 (2006) 12-40, doi:10.1016/j.jcp.2005.10.035.
! Reconstruct fluid forcing nodes from three regular fluid nodes and one
! no-slip wall point (affine 3-D interpolation). Geometry/stencils are fixed.
! No volume-sized distance fields, global point gathering, or linear indices.
module mod_ibm
  use mpi
  use mod_types, only: rp,i8,MPI_REAL_RP
  use mod_param, only: is_ibm,ibm_origin,ibm_size,nh_v,nh_g,datadir
  implicit none
  private
  public :: ibm_init,ibm_apply,ibm_diagnostics,ibm_finalize
  type :: component
    integer :: lower(3)=1,upper(3)=0
    integer, allocatable :: node(:,:),sample(:,:,:)
    real(rp), allocatable :: weight(:,:)
  end type
  type(component), save :: cu,cv,cw
  real(rp), save :: box_lo(3),box_hi(3)
  integer, save :: comm_ibm=MPI_COMM_NULL
  logical, save :: ready=.false.
contains
  subroutine fail(message)
    character(len=*), intent(in) :: message
    integer :: rank,status
    call MPI_COMM_RANK(comm_ibm,rank,status)
    print*, 'ERROR IBM, rank ',rank,': ',message
    call MPI_ABORT(comm_ibm,1,status)
    error stop
  end subroutine fail

  subroutine ibm_init(comm,ng,lo,hi,l,xc,xf,yc,yf,zc,zf)
    integer, intent(in) :: comm,ng(3),lo(3),hi(3)
    real(rp), intent(in) :: l(3)
    real(rp), intent(in) :: xc(1-nh_g:),xf(1-nh_g:),yc(1-nh_g:),yf(1-nh_g:),zc(1-nh_g:),zf(1-nh_g:)
    real(rp) :: length(3),side
    integer :: rank,status,counts(3),totals(3),d
    integer(i8) :: bytes,total_bytes
    if(.not.is_ibm) return
    comm_ibm=comm
    if(ready) call fail('initialization called twice')
    if(nh_v<1) call fail('at least one velocity halo layer is required')
    if(any(ng<5)) call fail('at least five cells per direction are required')
    side=0.15_rp*minval(l)
    length=ibm_size
    where(length<0._rp) length=side
    box_lo=ibm_origin
    if(box_lo(1)<0._rp) box_lo(1)=0.35_rp*l(1)-0.5_rp*length(1)
    if(box_lo(2)<0._rp) box_lo(2)=0.5_rp*(l(2)-length(2))
    if(box_lo(3)<0._rp) box_lo(3)=0._rp
    box_hi=box_lo+length
    if(any(length<=0._rp).or.any(box_lo<0._rp).or.any(box_hi>=l)) &
      call fail('box must have positive size and lie inside domain (z_min=0 is allowed)')
    if(box_lo(1)<=xf(2).or.box_hi(1)>=xf(ng(1)-2).or. &
       box_lo(2)<=yf(2).or.box_hi(2)>=yf(ng(2)-2).or.box_hi(3)>=zf(ng(3)-2)) &
      call fail('keep two cells between the box and X/Y boundaries and the upper Z boundary')
    do d=1,3
      select case(d)
      case(1)
        if(count(xc(1:ng(1))>=box_lo(1).and.xc(1:ng(1))<=box_hi(1))<2) &
          call fail('box needs at least two cell centres across X')
      case(2)
        if(count(yc(1:ng(2))>=box_lo(2).and.yc(1:ng(2))<=box_hi(2))<2) &
          call fail('box needs at least two cell centres across Y')
      case(3)
        if(count(zc(1:ng(3))>=box_lo(3).and.zc(1:ng(3))<=box_hi(3))<2) &
          call fail('box needs at least two cell centres across Z')
      end select
    end do
    call build_component(cu,ng,lo,hi,xf,yc,zc)
    call build_component(cv,ng,lo,hi,xc,yf,zc)
    call build_component(cw,ng,lo,hi,xc,yc,zf)
    counts=[size(cu%node,2),size(cv%node,2),size(cw%node,2)]
    call MPI_ALLREDUCE(counts,totals,3,MPI_INTEGER,MPI_SUM,comm,status)
    if(any(totals==0)) call fail('no forcing nodes found for a velocity component')
    bytes=int(sum(counts),i8)*(12_i8*storage_size(1)/8+3_i8*storage_size(1._rp)/8)
    call MPI_ALLREDUCE(bytes,total_bytes,1,MPI_INTEGER8,MPI_SUM,comm,status)
    call MPI_COMM_RANK(comm,rank,status)
    if(rank==0) then
      print*, 'IBM Yang--Balaras fixed box: lower corner = ',box_lo
      print*, 'IBM box size = ',length,'; forcing nodes u/v/w = ',totals
      print*, 'IBM compact interpolation storage, all ranks (MiB): ',real(total_bytes,rp)/1024._rp**2
      print*, 'IBM forcing precedes projection; post-projection residuals are in data/ibm_velocity.out.'
      call write_geometry()
    end if
    ready=.true.
  end subroutine ibm_init

  subroutine write_geometry()
    integer :: unit,status,j
    real(rp) :: vertices(3,8)
    vertices(:,1)=box_lo
    vertices(:,2)=[box_hi(1),box_lo(2),box_lo(3)]
    vertices(:,3)=[box_hi(1),box_hi(2),box_lo(3)]
    vertices(:,4)=[box_lo(1),box_hi(2),box_lo(3)]
    vertices(:,5)=[box_lo(1),box_lo(2),box_hi(3)]
    vertices(:,6)=[box_hi(1),box_lo(2),box_hi(3)]
    vertices(:,7)=box_hi
    vertices(:,8)=[box_lo(1),box_hi(2),box_hi(3)]
    open(newunit=unit,file=trim(datadir)//'ibm_box.vtk',status='replace',action='write',iostat=status)
    if(status/=0) call fail('cannot create data/ibm_box.vtk')
    write(unit,'(a)') '# vtk DataFile Version 3.0','Fixed Yang-Balaras immersed box','ASCII', &
                       'DATASET POLYDATA','POINTS 8 double'
    do j=1,8
      write(unit,'(3(es24.16,1x))') vertices(:,j)
    end do
    write(unit,'(a)') 'POLYGONS 6 30','4 0 3 2 1','4 4 5 6 7','4 0 1 5 4', &
                      '4 1 2 6 5','4 2 3 7 6','4 3 0 4 7'
    close(unit)
  end subroutine write_geometry

  pure real(rp) function distance(pos) result(phi)
    real(rp), intent(in) :: pos(3)
    real(rp) :: q(3)
    q=abs(pos-0.5_rp*(box_lo+box_hi))-0.5_rp*(box_hi-box_lo)
    phi=sqrt(sum(max(q,0._rp)**2))+min(maxval(q),0._rp)
  end function distance

  logical function forcing(idx,x,y,z) result(is_forcing)
    integer, intent(in) :: idx(3)
    real(rp), intent(in) :: x(1-nh_g:),y(1-nh_g:),z(1-nh_g:)
    integer :: i,j,k
    i=idx(1);j=idx(2);k=idx(3)
    is_forcing=.false.
    if(distance([x(i),y(j),z(k)])<=0._rp) return
    is_forcing=min(distance([x(i-1),y(j),z(k)]),distance([x(i+1),y(j),z(k)]), &
                   distance([x(i),y(j-1),z(k)]),distance([x(i),y(j+1),z(k)]), &
                   distance([x(i),y(j),z(k-1)]),distance([x(i),y(j),z(k+1)]))<=0._rp
  end function forcing

  subroutine ranges(axis,ng,lo,hi,left,right,first,last)
    real(rp), intent(in) :: axis(1-nh_g:),left,right
    integer, intent(in) :: ng,lo,hi
    integer, intent(out) :: first,last
    integer :: j
    first=hi+1;last=lo-1
    do j=lo,hi
      if(axis(j)>=left.and.axis(j)<=right) then
        first=min(first,j);last=max(last,j)
      end if
    end do
  end subroutine ranges

  subroutine build_component(c,ng,lo,hi,x,y,z)
    type(component), intent(inout) :: c
    integer, intent(in) :: ng(3),lo(3),hi(3)
    real(rp), intent(in) :: x(1-nh_g:),y(1-nh_g:),z(1-nh_g:)
    integer :: a(3),b(3),solid_a(3),solid_b(3),i,j,k,nfp,q
    ! Locate the small bounding region containing both the solid and its
    ! immediate fluid neighbours. Only interpolation lists persist on the GPU.
    call ranges(x,ng(1),1,ng(1),box_lo(1),box_hi(1),solid_a(1),solid_b(1))
    call ranges(y,ng(2),1,ng(2),box_lo(2),box_hi(2),solid_a(2),solid_b(2))
    call ranges(z,ng(3),1,ng(3),box_lo(3),box_hi(3),solid_a(3),solid_b(3))
    a=max(lo,solid_a-1);b=min(hi,solid_b+1)
    c%lower=max(lo,solid_a)-lo+1;c%upper=min(hi,solid_b)-lo+1
    nfp=0
    do k=a(3),b(3)
      do j=a(2),b(2)
        do i=a(1),b(1)
          if(forcing([i,j,k],x,y,z)) nfp=nfp+1
        end do
      end do
    end do
    allocate(c%node(3,nfp),c%sample(3,3,nfp),c%weight(3,nfp))
    q=0
    do k=a(3),b(3)
      do j=a(2),b(2)
        do i=a(1),b(1)
          if(.not.forcing([i,j,k],x,y,z)) cycle
          q=q+1
          c%node(:,q)=[i,j,k]-lo+1
          call stencil([i,j,k],ng,x,y,z,c%sample(:,:,q),c%weight(:,q))
          c%sample(:,:,q)=c%sample(:,:,q)-spread(lo-1,2,3)
          if(any(c%sample(:,:,q)<spread(1-nh_v+0*lo,2,3)).or. &
             any(c%sample(:,:,q)>spread(hi-lo+1+nh_v,2,3))) call fail('interpolation exceeds velocity halo')
        end do
      end do
    end do
    call map_points(c%node,c%sample,c%weight)
  end subroutine build_component

  pure function cross(a,b) result(c)
    real(rp), intent(in) :: a(3),b(3)
    real(rp) :: c(3)
    c=[a(2)*b(3)-a(3)*b(2),a(3)*b(1)-a(1)*b(3),a(1)*b(2)-a(2)*b(1)]
  end function cross

  subroutine stencil(idx,ng,x,y,z,sample,weight)
    integer, intent(in) :: idx(3),ng(3)
    real(rp), intent(in) :: x(1-nh_g:),y(1-nh_g:),z(1-nh_g:)
    integer, intent(out) :: sample(3,3)
    real(rp), intent(out) :: weight(3)
    integer :: candidates(3,26),order(26),tmp,i,j,k,nc,a,b,c,r,s
    real(rp) :: pos(3),wall(3),probe(3),scale(3),delta(3),coords(3,26),dist(26),v1(3),v2(3),v3(3),det
    pos=[x(idx(1)),y(idx(2)),z(idx(3))]
    wall=max(box_lo,min(box_hi,pos))
    probe=wall+1.5_rp*(pos-wall)
    scale=[0.5_rp*(x(idx(1)+1)-x(idx(1)-1)),0.5_rp*(y(idx(2)+1)-y(idx(2)-1)), &
           0.5_rp*(z(idx(3)+1)-z(idx(3)-1))]
    delta=(pos-wall)/scale
    nc=0
    do k=max(1,idx(3)-1),min(ng(3),idx(3)+1)
      do j=max(1,idx(2)-1),min(ng(2),idx(2)+1)
        do i=max(1,idx(1)-1),min(ng(1),idx(1)+1)
          if(all([i,j,k]==idx)) cycle
          if(distance([x(i),y(j),z(k)])<=0._rp) cycle
          ! Do not use any forcing node as an interpolation donor. This is
          ! evaluated analytically even across MPI boundaries: no allgather,
          ! no order-dependent in-place update and no full-field snapshot.
          if(forcing([i,j,k],x,y,z)) cycle
          nc=nc+1;candidates(:,nc)=[i,j,k]
          coords(:,nc)=([x(i),y(j),z(k)]-wall)/scale
          dist(nc)=sum(([x(i),y(j),z(k)]-probe)**2)
          order(nc)=nc
        end do
      end do
    end do
    do r=2,nc
      tmp=order(r);s=r-1
      do while(s>=1)
        if(dist(order(s))<=dist(tmp)) exit
        order(s+1)=order(s);s=s-1
      end do
      order(s+1)=tmp
    end do
    ! The 4-point affine fit is reduced to a 3x3 system by subtracting
    ! the wall value (zero). Use mesh-scaled coordinates, not global indices.
    do a=1,nc-2
      v1=coords(:,order(a))
      do b=a+1,nc-1
        v2=coords(:,order(b))
        do c=b+1,nc
          v3=coords(:,order(c));det=dot_product(v1,cross(v2,v3))
          if(abs(det)<1.e-5_rp*sqrt(sum(v1*v1)*sum(v2*v2)*sum(v3*v3))) cycle
          weight=[dot_product(delta,cross(v2,v3)),dot_product(v1,cross(delta,v3)), &
                  dot_product(v1,cross(v2,delta))]/det
          if(sum(abs(weight))>8._rp) cycle
          sample(:,1)=candidates(:,order(a));sample(:,2)=candidates(:,order(b));sample(:,3)=candidates(:,order(c))
          return
        end do
      end do
    end do
    print*, 'IBM forcing-node global indices: ',idx,'; regular fluid donors: ',nc
    call fail('cannot construct a regular affine stencil; refine grid or move/resize the box')
  end subroutine stencil

  subroutine map_points(node,sample,weight)
    integer, intent(in) :: node(:,:),sample(:,:,:)
    real(rp), intent(in) :: weight(:,:)
    if(size(node,2)==0) return
    !$acc enter data copyin(node,sample,weight)
  end subroutine map_points

  subroutine ibm_apply(n,nh,u,v,w)
    integer, intent(in) :: n(3),nh
    real(rp), intent(inout) :: u(1-nh:,1-nh:,1-nh:),v(1-nh:,1-nh:,1-nh:),w(1-nh:,1-nh:,1-nh:)
    if(.not.is_ibm) return
    if(.not.ready) call fail('apply called before initialization')
    call apply_component(nh,cu%lower,cu%upper,cu%node,cu%sample,cu%weight,u)
    call apply_component(nh,cv%lower,cv%upper,cv%node,cv%sample,cv%weight,v)
    call apply_component(nh,cw%lower,cw%upper,cw%node,cw%sample,cw%weight,w)
  end subroutine ibm_apply

  subroutine apply_component(nh,lower,upper,node,sample,weight,arr)
    integer, intent(in) :: nh,lower(3),upper(3),node(:,:),sample(:,:,:)
    real(rp), intent(in) :: weight(:,:)
    real(rp), intent(inout) :: arr(1-nh:,1-nh:,1-nh:)
    integer :: i,j,k,q,s,npoints,ia,ib,ja,jb,ka,kb
    real(rp) :: target
    ia=lower(1);ib=upper(1);ja=lower(2);jb=upper(2);ka=lower(3);kb=upper(3)
    !$acc parallel loop collapse(3) default(present) async(1)
    do k=ka,kb
      do j=ja,jb
        do i=ia,ib
          arr(i,j,k)=0._rp
        end do
      end do
    end do
    npoints=size(node,2)
    if(npoints==0) return
    !$acc parallel loop default(present) private(target,s,i,j,k) async(1)
    do q=1,npoints
      target=0._rp
      do s=1,3
        i=sample(1,s,q);j=sample(2,s,q);k=sample(3,s,q)
        target=target+weight(s,q)*arr(i,j,k)
      end do
      arr(node(1,q),node(2,q),node(3,q))=target
    end do
  end subroutine apply_component

  subroutine ibm_diagnostics(nh,u,v,w,solid_max,residual_max)
    integer, intent(in) :: nh
    real(rp), intent(in) :: u(1-nh:,1-nh:,1-nh:),v(1-nh:,1-nh:,1-nh:),w(1-nh:,1-nh:,1-nh:)
    real(rp), intent(out) :: solid_max,residual_max
    real(rp) :: solid,residual,values(2)
    integer :: status
    solid_max=0._rp;residual_max=0._rp
    if(.not.is_ibm) return
    !$acc wait(1)
    call measure_component(nh,cu%lower,cu%upper,cu%node,cu%sample,cu%weight,u,solid,residual)
    solid_max=max(solid_max,solid);residual_max=max(residual_max,residual)
    call measure_component(nh,cv%lower,cv%upper,cv%node,cv%sample,cv%weight,v,solid,residual)
    solid_max=max(solid_max,solid);residual_max=max(residual_max,residual)
    call measure_component(nh,cw%lower,cw%upper,cw%node,cw%sample,cw%weight,w,solid,residual)
    values=[max(solid_max,solid),max(residual_max,residual)]
    call MPI_ALLREDUCE(MPI_IN_PLACE,values,2,MPI_REAL_RP,MPI_MAX,comm_ibm,status)
    solid_max=values(1);residual_max=values(2)
  end subroutine ibm_diagnostics

  subroutine measure_component(nh,lower,upper,node,sample,weight,arr,solid,residual)
    integer, intent(in) :: nh,lower(3),upper(3),node(:,:),sample(:,:,:)
    real(rp), intent(in) :: weight(:,:),arr(1-nh:,1-nh:,1-nh:)
    real(rp), intent(out) :: solid,residual
    real(rp) :: target
    integer :: i,j,k,q,s,npoints,ia,ib,ja,jb,ka,kb
    ia=lower(1);ib=upper(1);ja=lower(2);jb=upper(2);ka=lower(3);kb=upper(3)
    solid=0._rp;residual=0._rp
    !$acc data copy(solid,residual)
    !$acc parallel loop collapse(3) default(present) reduction(max:solid)
    do k=ka,kb
      do j=ja,jb
        do i=ia,ib
          solid=max(solid,abs(arr(i,j,k)))
        end do
      end do
    end do
    npoints=size(node,2)
    if(npoints>0) then
      !$acc parallel loop default(present) private(target,s,i,j,k) reduction(max:residual)
      do q=1,npoints
        target=0._rp
        do s=1,3
          i=sample(1,s,q);j=sample(2,s,q);k=sample(3,s,q)
          target=target+weight(s,q)*arr(i,j,k)
        end do
        residual=max(residual,abs(arr(node(1,q),node(2,q),node(3,q))-target))
      end do
    end if
    !$acc end data
  end subroutine measure_component

  subroutine free_component(c)
    type(component), intent(inout) :: c
    if(.not.allocated(c%node)) return
    call unmap_points(c%node,c%sample,c%weight)
    deallocate(c%node,c%sample,c%weight)
  end subroutine free_component

  subroutine unmap_points(node,sample,weight)
    integer, intent(in) :: node(:,:),sample(:,:,:)
    real(rp), intent(in) :: weight(:,:)
    if(size(node,2)==0) return
    !$acc exit data delete(node,sample,weight)
  end subroutine unmap_points

  subroutine ibm_finalize()
    call free_component(cu);call free_component(cv);call free_component(cw)
    ready=.false.;comm_ibm=MPI_COMM_NULL
  end subroutine ibm_finalize
end module mod_ibm
