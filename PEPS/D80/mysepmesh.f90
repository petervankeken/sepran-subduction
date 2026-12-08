program mysepmesh
implicit none
call startsepran
call sepmshmain
end

subroutine own_curve(ifunc,icurve,coor,npoints,ndim)
implicit none
integer :: ifunc,icurve
integer :: npoints,ndim
real(kind=8) :: coor(ndim,npoints)
integer :: Ncian,ic_start_cian(10)
integer,parameter :: Ncianmax=1000
real(kind=8) :: xycian(2,Ncianmax)
integer :: ifirst,ip,i
data ifirst/0/
save ifirst,xycian,Ncian,ic_start_cian

if (icurve<3.or.icurve>9) then
   write(6,*) 'PERROR(own_curve): icurve=',icurve
   call instop 
endif
ic_start_cian(1)=1
if (ifirst==0) then
    ifirst=1
    call system('cat cian_velocities.dat  | wc -l > N.dat')
    open(9,file='N.dat')
    read(9,*) Ncian
    close(9)
    if (Ncian>Ncianmax) then
       write(6,*) 'own_curve: too much for me'
       call instop
    endif
    open(9,file='cian_velocities.dat')
    do i=1,Ncian
       read(9,*) xycian(1,i),xycian(2,i)
    enddo
    write(6,*) xycian(2,1)
    open(9,file='cian_start.dat')
    do i=3,8
      read(9,*) ic_start_cian(i-1)
      write(6,*) xycian(2,ic_start_cian(i-1))
    enddo
 endif

ip=ic_start_cian(icurve-2)
write(6,*) 'own_curve: icurve,ip = ',icurve,ip,npoints
coor(:,1:npoints)=xycian(:,ip:ip+npoints)

end subroutine own_curve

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
