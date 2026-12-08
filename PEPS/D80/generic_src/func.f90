! *************************************************************
! *   FUNC
! *
! *   ICHOIS=10,11: Specify horizontal (or vertical) velocity in slab,
! *   parallel to top of slab.
! *
! *   PvK 110100
! *
! *   Rewritten for high resolution slab surface imported from file
! *   (rather than defined by splines)
! *************************************************************
real(kind=8) function func(ichoice,x,y,z)
use control
use sepmodulecons
implicit none
integer :: ichoice
real(kind=8) :: x,y,z
integer :: interval
real(kind=8) :: x1,y1,x2,y2,alpha,funcbc
integer :: NPOINT,i,ifirst
real(kind=8) :: slab_velocity,lengthh,vgrad_length
integer,parameter :: NMAX=15,NMAX2=2000
integer :: linepoints(2,NMAX),toppoints(NMAX),n,i1,i2,ibegin,iend
real(kind=8) :: xch,ych,velvec1,velvec2,xa(NMAX),ya(NMAX),yp1,yp2,y2a(NMAX)
real(kind=8) :: dx,dy,dist,xtop,ytop,distmin,dxtop,dist1,dist2
real(kind=8) :: xt(NMAX2),yt(NMAX2),GDH1,T_for_young_lithosphere
real(kind=8) :: age_at_trench,Tmantle,topography,zd,xslab,yslab
real(kind=8) :: age_of_overriding_plate,crustal_geotherm,outflowbc_depth
integer :: type_of_overriding_plate
integer :: mindist,N1,type_at_trench
logical :: inthisinterval
real(kind=8) :: vel1,vel2,vel,dxs,dys,length_all,u_straight,v_straight
save ifirst,n,xa,ya,y2a,u_straight,v_straight
data ifirst/0/
data (toppoints(i),i=1,7)/1,5,6,7,8,9,10/

slab_velocity=rlcons(35)
age_at_trench=rlcons(22)     
Tmantle = rlcons(5)
type_at_trench = incons(14)
type_of_overriding_plate=incons(15)
age_of_overriding_plate=rlcons(23)
outflowbc_depth = scalars(17)


!     *** Prepare coefficients for spline that defines the slab surface
if (ifirst==0) then
   do i=1,7
      xa(i) = userp(2*toppoints(i)-1)
      ya(i) = userp(2*toppoints(i))
      write(6,'(i5,2f12.3)') i,xa(i),ya(i)
   enddo
   yp1=1e30
   yp2=1e30
   call spline(xa,ya,7,yp1,yp2,y2a)
   ifirst=1
   dxs=xa(1)-xa(7)
   dys=ya(1)-ya(7)
   length_all=sqrt(dxs*dxs+dys*dys)
   u_straight=dxs/length_all
   v_straight=-dys/length_all
endif

!     *** Calculate velocity in the slab. Assume velocity is parallel
!     *** to that portion of the top of the slab that is closest to the
!     *** current point.
if (ichoice==2) then
   ! Initial condition for temperature

   ! Figure out whether I am in the slab or in the wedge/overriding plate
   xslab = x
   call splint(xa,ya,y2a,7,xslab,yslab)

   if (y>yslab+1e-5) then
      ! above slab; use geotherm of overriding plate
      func = funcbc(2,x,y,z)
   else
      ! In slab; use oceanic temperature profile
      func = funcbc(1,x,y,z)
   endif

else if (ichoice==10.or.ichoice==11) then

   ! find out which subcurve this point is closest to
   mindist=0 
   distmin=1e30
   do i=1,7
      dx = x-xa(i)
      dy = y-ya(i)
      dist = sqrt(dx*dx+dy*dy)
      if (dist<distmin) then
              distmin = dist
              mindist = i
      endif
   enddo
   if (mindist==0) then
      write(6,*) 'PERROR(func): mindist  = 0'
      call instop
   endif
   if (mindist==1) then
      ibegin = 1
      iend = 2
   else if (mindist==7) then
      ibegin = 6
      iend = 7
   else
      ibegin = mindist-1
      iend = mindist+1
   endif
        
   dxtop = (xa(iend)-xa(ibegin))*0.001
   distmin = 1e30
   mindist=0
   do i=1,1001
      xtop = xa(ibegin)+(i-1)*dxtop
      call splint(xa,ya,y2a,7,xtop,ytop)
      dx = x-xtop
      dy = y-ytop
      dist = sqrt(dx*dx+dy*dy)
      if (dist<distmin) then
         mindist=i
         distmin = dist
      endif
   enddo
   if (mindist==0) then
      write(6,*) 'PERROR(func): mindist=0'
      call instop
   endif
   if (mindist==1) then
      i1 = 1
      i2 = 2
   else if (mindist==1001) then
      i1 = 1000
      i2 = 1001
   else
      ! Interval is either to the left or the right
      xtop = xa(ibegin)+(mindist-2)*dxtop
      call splint(xa,ya,y2a,7,xtop,ytop)
      dx = x-xtop
      dy = y-ytop
      dist1 = sqrt(dx*dx+dy*dy)
      xtop = xa(ibegin)+mindist*dxtop
      call splint(xa,ya,y2a,7,xtop,ytop)
      dx = x-xtop
      dy = y-ytop
      dist2 = sqrt(dx*dx+dy*dy)
      if (dist1>dist2) then
         i1 =mindist
         i2 =mindist+1
      else
         i1 =mindist-1
         i2 =mindist
      endif
   endif

   x1 = xa(ibegin)+(i1-1)*dxtop
   x2 = xa(ibegin)+(i2-1)*dxtop
   call splint(xa,ya,y2a,7,x1,y1)
   call splint(xa,ya,y2a,7,x2,y2)
   lengthh  = sqrt((x1-x2)*(x1-x2)+(y1-y2)*(y1-y2))
   if (ichoice==10) func = slab_velocity*(x2-x1)/lengthh
   if (ichoice==11) func = slab_velocity*(y2-y1)/lengthh 
  ! if (ichoice==10.and.y<-200) write(6,*) 'func10: ',func

else if (ichoice==30) then
   func = slab_velocity*u_straight
else if (ichoice==31) then
   func = slab_velocity*v_straight
else if (ichoice == 101) then
   func = x
else if (ichoice == 102) then
   func = y
else if (ichoice == 103) then
   func = 2*x*x+y*y
else if (ichoice == 104) then
   func = x*x+2*y*y
else
   write(6,*) 'PERROR(func): ichoice<>10,11'
   call instop

endif

return
end function func
        
real(kind=8) function topography(x)
use control
implicit none 
real(kind=8) :: xcoast,xtrench,trench_depth,x
logical :: first
save first
data first/.true./
       
xcoast=userp(2*17-1)
xtrench=userp(1)
trench_depth=userp(2)
 
if (x<=xcoast) then
   topography = trench_depth*(xcoast-x)/(xcoast-xtrench)
else 
   topography = 0
endif
if (first) then
   write(6,'(''topo: '',3f8.3)') xcoast,xtrench,trench_depth
   first=.false.
endif

return
end function topography
