! *************************************************************
! *     FUNCBC
! *
! *     Specify boundary values through a function. Used in
! *     ESSENTIAL BOUNDARY CONDITIONS, with FUNC=ICHOIS
! *
! *
! *     Parameters:
! *     ICHOIS i  toggle between different options 
! *     X,Y    i  coordinates in km. Y is negative for depth below
! *            i     sea level
! *     Z      d  unused (2D model)
! *
! *     Output:
! *     ichoice=1:  temperature (in C) of ingoing oceanic lithosphere
! *           =2:  temperature (in C) of lithosphere of overriding plate. 
! *     ichoice=10,11: velocity components in slab
! *
! *     PvK 102000
! *************************************************************
real(kind=8) function funcbc(ichoice,x,y,z)
use control
use sepmodulecons
implicit none
real(kind=8) ::  x,y,z,crustal_geotherm,func,T_in_from_Simon
real(kind=8) ::  vgrad_length,topography,zd
real(kind=8) ::  T_for_young_lithosphere,age_at_trench,Tmantle
real(kind=8) ::  Tmod_for_young_lithosphere,T_GDH1
real(kind=8) ::  depth_of_cold_zone
real(kind=8) ::  xch,ych,xfull,yfull,vreduction,depth
integer :: ichoice,type_at_trench,type_of_overriding_plate
real(kind=8) ::  age_of_overriding_plate,outflowbc_depth
real(kind=8) :: smoothstep,adiabat,GDH1
integer :: i1,i2
real(kind=8) :: y1,y2,vel1,vel2,vel

vgrad_length=rlcons(10)
type_at_trench=incons(14)
age_at_trench=rlcons(22)
type_of_overriding_plate=incons(15)
age_of_overriding_plate=rlcons(23)
if (age_at_trench==0) then
   write(6,*) 'PERROR(funcbc): age_at_trench=0'
   write(6,*) 'Check value for real constant #23'
   call instop
endif
Tmantle = rlcons(5)
xch = rlcons(12)
ych = rlcons(13)
xfull = rlcons(14)
yfull = rlcons(15)
vreduction = rlcons(16)
outflowbc_depth = scalars(17)

if (ichoice>=51.and.ichoice<=54) then
   ! interpolate from Cian's velocities
   if (.not.UVcian_bc) then
      write(6,*) 'PERROR(func): ichoice=51,52 but UVcian_bc=',UVcian_bc
      call instop
   endif
   i1=1
   i2=2
   do
      y1=UVcian(2,i1)
      y2=UVcian(2,i2)
      if (y<=y1 .and. y>= y2) then
         vel1=UVcian(3+ichoice-51,i1)
         vel2=UVcian(3+ichoice-51,i2)
         funcbc=vel1+(y-y1)/(y2-y1)*(vel2-vel1)
         exit
      endif
      i1=i1+1
      i2=i2+1
      if (i2>NUVcian) then
         write(6,*) 'PERROR(funcbc): i2>NUVcian ',i2,NUVcian
         write(6,*) 'y: ',UVcian(2,1),UVcian(2,NUVcian)
         write(6,*) 'y1,y,y2: ',y1,y,y2
         write(6,*) 'i1,i2: ',i1,i2
         call instop
      endif
   enddo
   return ! to avoid further tapering...
endif
   
zd = topography(x)
depth=userp(2)
if (ichoice==1) then
   ! inflow. y is depth in km. 

   if (type_at_trench.eq.2) then
     ! *** For young slab use error function profile
     funcbc = T_for_young_lithosphere(y-zd,age_at_trench,Tmantle)  !!? + 0.3*(depth-y)
     ! write(6,'(''funcbc: '',3f12.3)') depth,y-depth,funcbc
   else if (type_at_trench.eq.3) then
!    write(6,'(''call T_GDH1: '',2f12.3,$)') zd-y,age_at_trench
     !! T_GDH1 relies on sampled 1D lines at 5 Myr intervals
     ! funcbc = T_GDH1(y-zd,age_at_trench,Tmantle) 
     funcbc = GDH1(zd-y,age_at_trench) -0.3*(zd-y) ! GDH1 includes adiabat

!    write(6,'(f12.3)') funcbc
   else if (type_at_trench.eq.1) then
     ! For old slab use Simon's profile:
     write(6,*) 'PERROR(funcbc): type_at_trench=1 is obsolete'
   endif
 
   if (y>-10 .and. x<30) then
      write(6,'(''funcbc-1 '',5f12.3)') x,y,zd,y-zd,funcbc
   endif

else if (ichoice==2) then
   ! geotherm of overriding plate
   if (type_of_overriding_plate==2) then
      ! funcbc=GDH1(zd-y,age_of_overriding_plate)
      ! use oceanic plate 
      if (y >= -120d0) then
          funcbc = T_for_young_lithosphere(y-depth,age_of_overriding_plate,Tmantle) !!? + 0.3*(depth-y)
       else
          funcbc = Tmantle
       endif
   else if (type_of_overriding_plate==1) then
      ! use geotherm of a continental plate with specified heat
      ! production in a 3 layer model
      if (y>=outflowbc_depth) then
         funcbc = crustal_geotherm(-y+zd,Tmantle)  !!? -0.3*y
      else 
         funcbc = 1421.5  !!? - 0.3*y
      endif
   else
      write(6,*) 'PERROR(funcbc): type_of_overriding_plate=',type_of_overriding_plate
      write(6,*) 'but should be 1 or 2'
      write(6,*) 'check integer constant #15'
      call instop
   endif
   if (y>-10 .and. x<30) then
      write(6,'(''funcbc-2 '',5f12.3)') x,y,zd,y-zd,funcbc
   endif

else if (ichoice>=10) then

   if (ichoice == 20 .or. ichoice==21 .or. ichoice==40 .or. ichoice==41) then
      funcbc = func(ichoice-10,x,y,z)
      return
   endif
   ! velocity in top of slab
   if (y>ych) then
      funcbc = 0
   else if (y>yfull) then
       funcbc = func(ichoice,x,y,z)*vreduction
   else
       funcbc = func(ichoice,x,y,z)
   endif
   ! Smear out velocity boundary condition in tip of wedge
   if (vgrad_length>0) then
      if (y<=ych.and.y>=(ych-vgrad_length)) then
         ! write(6,'(''funcbc corrected-1: '',i5,2f12.3,$)') ichoice-9,ych-y,funcbc
         funcbc = funcbc*smoothstep((ych-y)/vgrad_length)
         !funcbc = funcbc*(ych-y)/vgrad_length
         ! write(6,'(3f12.3)') x,y,funcbc
      endif
      if (y<=yfull.and.y>=(yfull-vgrad_length)) then
         !write(6,'(''funcbc corrected: '',i5,4f12.3,$)') ichoice-9,x,y,yfull-y,funcbc 
         funcbc = vreduction*funcbc + funcbc*(1-vreduction)*smoothstep((yfull-y)/vgrad_length)
         !funcbc = vreduction*funcbc + funcbc*(1-vreduction)*(yfull-y)/vgrad_length
         !write(6,'(f12.3)') funcbc
      endif
   endif

endif
   
return
end function funcbc

        real(kind=8) function smoothstep(x)
        implicit none
        real(kind=8) :: x

        if (x<0.0_8) then
           smoothstep=0.0_8
        else if (x>1.0_8) then
           smoothstep=1.0_8
        else
           smoothstep=x*x*(3-2*x)
        endif
        return
        end function smoothstep
