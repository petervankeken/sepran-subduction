program divuetc
implicit none
real(kind=8) :: x(6),y(6),u(6),v(6),p(6)
real(kind=8) :: xc,yc,divuc,grad2uc(2),gradp(2)
integer :: i,npelm

! standard quadratic triangle
x(1)=0
x(2)=0.5
x(3)=1
x(4)=0.5
x(5)=0
x(6)=0
y(1)=0
y(2)=0
y(3)=0
y(4)=0.5
y(5)=1
y(6)=0.5
npelm=6
xc=sum(x(1:npelm))/npelm
yc=sum(y(1:npelm))/npelm

do i=1,npelm
   u(i) = x(i)*x(i)+y(i)*y(i)
   v(i) = 2*u(i)
enddo
do i=1,npelm,2
   p(i) = 3*x(i) + 5*y(i)
enddo
call find_divu_grad2u(x,y,u,v,p,xc,yc,npelm,divuc,grad2uc,gradp)

write(6,'(''div u   : '',2e15.7)') divuc,2*xc+4*yc
write(6,'(''grad2u  : '',2e15.7)') grad2uc(1),4.0
write(6,'(''grad2v  : '',2e15.7)') grad2uc(2),8.0
write(6,'(''gradpx  : '',2e15.7)') gradp(1),3.0
write(6,'(''gradpy  : '',2e15.7)') gradp(2),5.0


end program divuetc

subroutine find_divu_grad2u(x,y,u,v,p,xc,yc,npelm,divuc,grad2uc,gradp)
implicit none
integer,intent(in) :: npelm
real(kind=8),intent(in) :: x(npelm),y(npelm),u(npelm),v(npelm),p(npelm),xc,yc
real(kind=8),intent(out) :: divuc,grad2uc(2),gradp(2)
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
write(6,'(''phil : '',4f12.3)') (phil(i),i=1,3),suml
write(6,'(''   b : '',3f12.3)') (b(i),i=1,3)
write(6,'(''   c : '',3f12.3)') (c(i),i=1,3)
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
divuc=dudx+dvdy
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
grad2uc(1)=d2udx2+d2udy2
grad2uc(2)=d2vdx2+d2vdy2

! find grad P in centroid
gradp=0
write(6,'(''p : '',6f12.3)') (p(j),j=1,6)
do j=1,3
   gradp(1)=gradp(1)+p(2*j-1)*b(j)
   gradp(2)=gradp(2)+p(2*j-1)*c(j)
enddo

end subroutine find_divu_grad2u

      
! *************************************************************
! *    TRILIN
! *
! *    Determine coefficients of shapefunctions of linear triangle
! *    
! *    PvK 170590
! *************************************************************
subroutine trilin(x,y,a,b,c,area_element)
implicit none
real(kind=8) ::  x(3),y(3),a(3),b(3),c(3)
real(kind=8) :: delta,area_element,inv_delta
integer :: i
 
a(1) = x(2)*y(3) - y(2)*x(3)
a(2) = -x(1)*y(3) + y(1)*x(3)
a(3) = x(1)*y(2) - y(1)*x(2)
b(1) = y(2)-y(3)
b(2) = y(3)-y(1)
b(3) = y(1)-y(2)
c(1) = x(3)-x(2)
c(2) = x(1)-x(3)
c(3) = x(2)-x(1)
delta = -c(3)*b(1) + b(3)*c(1)
area_element = abs(delta)*0.5
if (delta.eq.0) then
   write(6,*) 'PERROR(trilin): surface of element is zero'
   stop
endif
inv_delta=1d0/delta
do i=1,3
   a(i) = a(i)*inv_delta
   b(i) = b(i)*inv_delta
   c(i) = c(i)*inv_delta
enddo

end subroutine trilin
