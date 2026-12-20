subroutine couplingout(isol,bounds)
use sepran_interface
use sepmodulemain
use sepmodulekmesh
use sepmodulemesh
use sepmodulemeshinf
use sepmodulekprob
use sepmoduleprobinf
implicit none
integer,intent(in) :: isol
real(kind=8) :: bounds(2,2)
integer :: idof,inod_here,lenarr
real(kind=8) :: divu

call sepactsolbf1(isol)
!call sepgetmeshinfo(ndim,npoint,npelm,nelgrp,nelem)
!nphys=3 ! for isol(:,1)
 
call couplingout01(npoint,npelm,nelem,nphys,ndim,ks(isol)%sol,coor,kmeshc,kprobp,bounds)

end subroutine couplingout

subroutine couplingout01(npoint,npelm,nelem,nphys,ndim,usol,coor,kmeshc,kprobp,bounds)
integer,intent(in) :: npoint,npelm,nelem,nphys,ndim
real(kind=8) :: usol(*),coor(ndim,npoint),bounds(2,2)
integer :: kmeshc(*),kprobp(npoint,nphys)
integer :: i,j,ip,idof,ipelem(6)
real(kind=8) :: quad(6),x(6),y(6),u(6),v(6),p(6)
real(kind=8) :: xc,yc,uc,vc,pc,divu,grad2u(2),gradp(2)
logical :: out,velocity_here

if (npelm /= 6) then
   write(6,*) 'PERROR(couplingout01): npelm <> 6 ',npelm
   call instop
endif

write(6,*) 'xbounds: ',bounds(1,1),bounds(1,2)
write(6,*) 'ybounds: ',bounds(2,1),bounds(2,2)

open(9,file='centroids.dat')
open(10,file='elements.dat')
ip=0
do i=1,nelem
   out=.true.
   j=1
   do j=1,npelm
      ipelem(j)=kmeshc(ip+j)
      x(j) = coor(1,ipelem(j))
      y(j) = coor(2,ipelem(j))
   enddo
   ! centroid
   xc=sum(x(1:npelm))/npelm
   yc=sum(y(1:npelm))/npelm
   if (xc>=bounds(1,1).and.xc<=bounds(1,2).and.yc>=bounds(2,1).and.yc<=bounds(2,2)) out=.false.
   write(7,*) xc,yc,out
   if (.not.out) then
      ! centroid is within the domain
      ! check if velocity is defined; vertices only
      velocity_here=.true.
      if (kprobp(ipelem(1),1)==0 .or. kprobp(ipelem(3),1)==0 .or. kprobp(ipelem(5),1)==0) then
         velocity_here=.false.
      else
         do j=1,npelm,2
            u(j)=usol(kprobp(ipelem(j),1))     
            v(j)=usol(kprobp(ipelem(j),2))     
            p(j)=usol(kprobp(ipelem(j),3))     
         enddo
         do j=2,npelm,2
            u(j)=usol(kprobp(ipelem(j),1))     
            v(j)=usol(kprobp(ipelem(j),2))     
            p(j)=0d0
         enddo
         uc=sum(u(1:npelm))/npelm
         vc=sum(v(1:npelm))/npelm
         pc=sum(p(1:npelm))/3
         call find_divu_grad2u(x,y,u,v,p,xc,yc,npelm,divu,grad2u,gradp)
         write(9,'(i6,10e15.7)') i,xc,yc,uc,vc,pc,divu,grad2u(1),grad2u(2),gradp(1),gradp(2)
         do j=1,6
            write(10,'(2f12.4)') x(j),y(j)
         enddo
         write(10,'(2f12.4)') x(1),y(1)
         write(10,'(''> '')')
      endif
   endif
   ip=ip+npelm
enddo
close(9)
close(10)

end subroutine couplingout01

subroutine find_divu_grad2u(x,y,u,v,p,xc,yc,npelm,divu,grad2u,gradp)
implicit none
integer,intent(in) :: npelm
real(kind=8),intent(in) :: x(npelm),y(npelm),u(npelm),v(npelm),p(npelm),xc,yc
real(kind=8),intent(out) :: divu,grad2u(2),gradp(2)
integer :: i,j
real(kind=8) :: xl(3),yl(3),phil(3),a(3),b(3),c(3),area,suml
real(kind=8) :: dldks1,dldks2,dldks3,dldet1,dldet2,dldet3
real(kind=8) :: dphidksi(6),dphideta(6),dudx,dvdy
real(kind=8) :: d2udx2,d2vdx2,d2udy2,d2vdy2
real(kind=8) :: d2phideta2(6),d2phidksi2(6)

! linear shape function
xl(1)=x(1)
xl(2)=x(3)
xl(3)=x(5)
yl(1)=y(1)
yl(2)=y(3)
yl(3)=y(5)
call trilin(xl,yl,a,b,c,area)
suml=0
do i=1,3
   phil(i) = a(i)+b(i)*xc+c(i)*yc
   suml=suml+phil(i)
enddo
!write(6,'(''phil : '',4f12.3)') (phil(i),i=1,3),suml
!write(6,'(''   b : '',3f12.3)') (b(i),i=1,3)
!write(6,'(''   c : '',3f12.3)') (c(i),i=1,3)
! slope of linear shape functions on reference triangle
dldks1=b(1)
dldks2=b(2)
dldks3=b(3)
dldet1=c(1)
dldet2=c(2)
dldet3=c(3)
! derivatives of shape functions with respect to xi
dphidksi(1) = (4*phil(1)-1d0)*dldks1
dphidksi(3) = (4*phil(2)-1d0)*dldks2
dphidksi(5) = (4*phil(3)-1d0)*dldks3
dphidksi(2) = 4*(dldks1*phil(2) + dldks2*phil(1))
dphidksi(4) = 4*(dldks2*phil(3) + dldks3*phil(2))
dphidksi(6) = 4*(dldks3*phil(1) + dldks1*phil(3))
! and with respect to eta
dphideta(1) = (4*phil(1)-1d0)*dldet1
dphideta(3) = (4*phil(2)-1d0)*dldet2
dphideta(5) = (4*phil(3)-1d0)*dldet3
dphideta(2) = 4*(dldet1*phil(2) + dldet2*phil(1))
dphideta(4) = 4*(dldet2*phil(3) + dldet3*phil(2))
dphideta(6) = 4*(dldet3*phil(1) + dldet1*phil(3))
! second derivatives d2phi/dksi2
d2phidksi2(1) = 4*dldks1*dldks1
d2phidksi2(3) = 4*dldks2*dldks2
d2phidksi2(5) = 4*dldks3*dldks3
d2phidksi2(2) = 8*dldks1*dldks2
d2phidksi2(4) = 8*dldks2*dldks3
d2phidksi2(6) = 8*dldks3*dldks1
! second derivatives d2phi/deta2
d2phideta2(1) = 4*dldet1*dldet1
d2phideta2(3) = 4*dldet2*dldet2
d2phideta2(5) = 4*dldet3*dldet3
d2phideta2(2) = 8*dldet1*dldet2
d2phideta2(4) = 8*dldet2*dldet3
d2phideta2(6) = 8*dldet3*dldet1

! find div.u in centroid
dudx=0.0
dvdy=0.0
do i=1,6
   dudx = dudx + u(i)*dphidksi(i)
   dvdy = dvdy + v(i)*dphideta(i)
enddo
divu=dudx+dvdy
! find nabla^2 u in centroid
d2udx2=0.0
d2vdx2=0.0
d2udy2=0.0
d2vdy2=0.0
do i=1,6
   d2udx2 = d2udx2 + u(i)*d2phidksi2(i)
   d2vdx2 = d2vdx2 + v(i)*d2phidksi2(i)
   d2udy2 = d2udy2 + u(i)*d2phideta2(i)
   d2vdy2 = d2vdy2 + v(i)*d2phideta2(i)
enddo
grad2u(1)=d2udx2+d2udy2
grad2u(2)=d2vdx2+d2vdy2

! find grad P in centroid
gradp=0
!write(6,'(''p : '',6f12.3)') (p(j),j=1,6)
do j=1,3
   gradp(1)=gradp(1)+p(2*j-1)*b(j)
   gradp(2)=gradp(2)+p(2*j-1)*c(j)
enddo

end subroutine find_divu_grad2u

      
