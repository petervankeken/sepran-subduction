program mysepmesh
implicit none
call startsepran
call sepmshmain
end

subroutine funccv(icurve,t,x,y,z)
use sepmodulecons
implicit none
integer icurve
real(kind=8) :: t,x,y,z
integer NMAX,NMAX2
parameter(NMAX=15,NMAX2=2000)
integer i,jcurve,j,iset
real(kind=8) :: xt(NMAX2,2),yt(NMAX2,2)
! We used to define 4 curves. Keep for ol' times sake,
! and just use first curve.
real(kind=8) :: xa(NMAX,4),ya(NMAX,4),y2(NMAX,4)
real(kind=8) :: yp1,yp2,xs,ys,xold,yold,dx
integer ifirst,int,N1,n

save y2,n,ifirst,xa,ya
data ifirst/0/

n=incons(1)
if (ifirst.eq.0) then
    write(6,*) '*******************************'
    write(6,*) 'Specification of points in top of surface'
    print *,' n = ',n
    xa(1,1) = 0d0
    ya(1,1) = rlcons(3)
    write(6,*) 'point ',1,xa(1,1),ya(1,1)
    do i=2,n
       xa(i,1) = rlcons(3*i-1)
       ya(i,1) = rlcons(3*i)
       write(6,*) 'point ',i,xa(i,1),ya(i,1)
    enddo
    yp1=1e30
    yp2=1e30
    call spline(xa(1,1),ya(1,1),n,yp1,yp2,y2(1,1))
    ifirst=1
 endif

if (icurve.ge.3.and.icurve.le.n+1) then
    ! Slab surface
    iset=1
    jcurve=icurve-2
    xs = xa(jcurve,iset) + (xa(jcurve+1,iset)-xa(jcurve,iset))*t
    call splint(xa(1,iset),ya(1,iset),y2(1,iset),n+1,xs,ys)
    x=xs
    y=ys
endif

end subroutine funccv

subroutine spline(x,y,n,yp1,ypn,y2)
integer :: n,NMAX
real(kind=8) :: yp1,ypn,x(n),y(n),y2(n)
parameter (NMAX=500)
integer :: i,k
real(kind=8) :: p,qn,sig,un,u(NMAX)

if (yp1.gt..99e30) then
   y2(1)=0.
   u(1)=0.
else
   y2(1)=-0.5
   u(1)=(3./(x(2)-x(1)))*((y(2)-y(1))/(x(2)-x(1))-yp1)
endif
do i=2,n-1
   sig=(x(i)-x(i-1))/(x(i+1)-x(i-1))
   p=sig*y2(i-1)+2.
   y2(i)=(sig-1.)/p
   u(i)=(6.*((y(i+1)-y(i))/(x(i+1)-x(i))-(y(i)-y(i-1))/(x(i)-x(i-1)))/(x(i+1)-x(i-1))-sig*u(i-1))/p
enddo
if (ypn.gt..99e30) then
   qn=0.
   un=0.
else
   qn=0.5
   un=(3./(x(n)-x(n-1)))*(ypn-(y(n)-y(n-1))/(x(n)-x(n-1)))
endif
y2(n)=(un-qn*u(n-1))/(qn*y2(n-1)+1.)
do k=n-1,1,-1
   y2(k)=y2(k)*y2(k+1)+u(k)
enddo
end

subroutine splint(xa,ya,y2a,n,x,y)
integer :: n,i
real(kind=8) :: x,y,xa(n),y2a(n),ya(n)
integer :: k,khi,klo
real(kind=8) :: a,b,h,ydum
save a,b,h,ydum

a=0d0
b=0d0
h=0d0

klo=1
khi=n
1 if (khi-klo.gt.1) then
    k=(khi+klo)/2
    if(xa(k).gt.x)then
      khi=k
    else
      klo=k
    endif
    goto 1
endif

h=xa(khi)-xa(klo)

if (h.eq.0.) stop 'bad xa input in splint'

a=(xa(khi)-x)/h
b=(x-xa(klo))/h

y=a*ya(klo)+b*ya(khi) + ((a**3d0-a)*y2a(klo)+(b**3d0-b)*y2a(khi))*(h**2d0)/6d0

ydum=a*ya(klo)
ydum=ydum+b*ya(khi)
y=ydum
ydum=(a**3-a)*y2a(klo)
ydum=ydum+(b**3-b)*y2a(khi)
ydum = ydum*(h**2)/6.
y = y+ydum

end
