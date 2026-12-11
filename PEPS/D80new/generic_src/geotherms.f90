! *************************************************************
! *   CRUSTAL_GEOTHERM
! * 
! *   Provide crustal geotherm as function of depth for three or four layer
! *   model
! *   -------------------------------------------- z=z1=-depth, T=T1=0C, q=q0
! *              upper crust H1, kc
! *   -------------------------------------------- z=z2, T=T2, q=q2
! *              middle crust H2, kc
! *   -------------------------------------------- z=z3, T=T3, q=q3
! *              lower crust H3, kc
! *   -------------------------------------------- z=z4, T=T4, q=q4
! *                mantle H=0, km
! * 
! *  EXAMPLE: 
! *   Assume two layer model
! *   Using H1=1.3e-6 W/m^3 (0>z>15 km)
! *         H2=0.27e-6 W/m^3 (-15>z>30 km)
! *         kc = 2.5 W/mK; km= 3.1 W/mK
! *   Boundary condition: surface heat flow is 65 mW/m^2, T=0.
! *   So, heat flow at z=30 km is 65 - H1*15km - H2*15km =41.5 mW/m^3
! *   Temperature in the upper crust is given by
! *   T = -H1*(z-z2)^2/2kc + q2*(z-z2)/kc+T2
! *   from which T2=331.5 C. Integrating through the lower crust
! *   yields T3=592.6 . Temperature gradient below crust is
! *   then 41.5e-3/3.1=13.3 C/km.
! *
! *   Non-dimensionalize heat production as in funccf.
! *   Non-dimensional heat flow by q'=rq, with r=1d0/(k*dT/dz)=
! *    1d0/(2.5*1/1e3)=400. 
! *
! *   PvK 102200
! *************************************************************
real(kind=8) function crustal_geotherm(z,Tmantle)
use control
use sepmodulecons
implicit none
real(kind=8) :: z
real(kind=8) :: H1,H2,H3,T3,T2,T1,z1,z2,z3,q1,q2,q3,q4
real(kind=8) :: z4,T4,Tmantle,depth,Tm_here
integer :: crustal_layers
real(kind=8),parameter :: kc=1,km=1.24
logical :: first
save first
data first/.true./

depth = userp(2*4)
z1 = -depth
crustal_layers=nint(rlcons(24))
z2 = rlcons(25)
z3 = rlcons(26)
z4 = rlcons(27)

H1 = rlcons(28)
H2 = rlcons(29)
H3 = rlcons(30)

q1 = rlcons(31)
if (int(z2)==0.or.int(z3)==0) then
   write(6,*) 'PERROR(crustal_geotherms): z2 or z3 is 0'
   write(6,*) 'check real constants #25 and #26'
   call instop
endif
if (H1<1e-9.or.H2<1e-9) then
   write(6,*) 'PERROR(crustal_geotherms): H1 or H2 is 0'
   write(6,*) 'check real constants #28 and #29'
   call instop
endif
if (q1<1e-9) then
   write(6,*) 'PERROR(crustal_geotherms): q1 is 0 '
   call instop
endif

q2 = q1 - (z2-z1)*H1
q3 = q2 - (z3-z2)*H2
q4 = q3 - (z4-z3)*H3
         
T1 = 0
T2 = -H1*(z2-z1)*(z2-z1)/(2d0*kc)+q1*(z2-z1)/kc+T1
T3 = -H2*(z3-z2)*(z3-z2)/(2d0*kc)+q2*(z3-z2)/kc+T2
T4 = -H3*(z4-z3)*(z4-z3)/(2d0*kc)+q3*(z4-z3)/kc+T3
if (first) then
   write(6,'(''************** Continental geotherm ********* '')')
   write(6,*) 'First  layer has thickness: ',z2-z1,' and H=',H1
   write(6,*) 'Second layer has thickness: ',z3-z2,' and H=',H2
   if (crustal_layers==3) then
      write(6,*) 'Third layer has thickness: ',z4-z3,' and H=',H3
   endif
   write(6,*)
   write(6,'(''At depth '',f8.2,'' T and heatflow are '',f8.1,f8.3)') z1,T1,q1/400d0
   write(6,'(''At depth '',f8.2,'' T and heatflow are '',f8.1,f8.3)') z2,T2,q2/400d0
   write(6,'(''At depth '',f8.2,'' T and heatflow are '',f8.1,f8.3)') z3,T3,q3/400d0
   if (crustal_layers==3) then
      write(6,'(''At depth '',f8.2,'' T and heatflow are '',f8.1,f8.3)') z4,T4,q4/400d0
   endif
   first=.false.
endif 

if (z<z2) then
   ! upper crust
   crustal_geotherm = -H1*(z-z1)*(z-z1)/(2d0*kc)+q1*(z-z1)/kc+T1
else if (z<z3) then
   crustal_geotherm= -H2*(z-z2)*(z-z2)/(2d0*kc)+q2*(z-z2)/kc+T2
else if (crustal_layers==3) then
   if (z<z4) then
     crustal_geotherm= -H3*(z-z3)*(z-z3)/(2d0*kc)+q3*(z-z3)/kc+T3
   else
     crustal_geotherm= T4 + q4/km*(z-z4)
   endif
else 
   crustal_geotherm= T3 + q3/km*(z-z3)
endif
Tm_here=Tmantle
crustal_geotherm = min(crustal_geotherm,Tm_here)

return
end function crustal_geotherm

! T_for_young_lithosphere
! y = depth below surface (not y-coordinate as in previous versions)
real(kind=8) function T_for_young_lithosphere(y,age,Tmantle)
use control
implicit none
 
real(kind=8) :: y,Tmantle,factor,rerf,y_red
real(kind=8) :: age,akappa,denom,depth,age_d,adiabat
   
! Don't forget to do the scaling here to provide the correct
! and shifted exponent for the errorfunction profile!
!
! Boundary condition:
!
!if (Tmantle/=1421.5d0) then
!   write(6,*) 'PERROR(T_for_young_lithosphere): '
!   write(6,*) 'Tmantle should be 1421.5' 
!   call instop
!endif
! limit age to 100 Myr to give the model a plate like behavior
age=min(age,100.0_8) 
age_d=age*1d6
age_d=365.25d0*24d0*3600d0*age_d
! *** Diffusivity consistent with scaling here: mantle k=3.1, rho=3300, cp=1250
akappa=0.751515d-6
denom=2.*dsqrt(akappa*age_d)/1000.
y_red=-y/denom
T_for_young_lithosphere=Tmantle*rerf(y_red)
! write(6,'(''Young lithosphere: '',5f12.5)') y,y_red,T_for_young_lithosphere,rerf(y_red),age
 
return
end function T_for_young_lithosphere

! T_GDH1
! Interpolate inflow temperature from GDH1
! Note: y is assumed to be depth in slab, not depth from sea level.
real(kind=8) function T_GDH1(x,y,age,Tmantle)
use control
implicit none
real(kind=8) :: x,y,age,gdh1(201),dummy,ydim,dy,dt,depth
real(kind=8) :: adiabat,Tmantle
integer :: ifirst,ihi,ilo,itype,n,i,count
character(len=200) :: fname
save ifirst,gdh1,count
data ifirst,count/0,0/

write(6,*) 'PERROR: T_GDH1 needs fixing of adiabat before using here'
call instop

if (nint(Tmantle*10)/=14215) then
   write(6,*) 'PERROR(T_GDH1): Tpot = 1421.5'
   write(6,*) 'Fix Tmantle in input: ',Tmantle
   call instop
endif

         
if (ifirst==0) then
   ifirst=1
   write(fname,'(''../../GDH1/temp'',i3.3,''.p'')') nint(age)
   write(6,*) 'reading GDH1 from: ',fname(1:80)
   open(91,file=fname)
   read(91,*) itype,n
   if (n.lt.101) then
      write(6,*) 'PERROR(T_GDH1): error with n=',itype,n
      call instop
   endif
   do i=1,201
      read(91,*) dummy,gdh1(i)
      !write(6,*) 'GDH1 input: ',i,gdh1(i)
   enddo
   close(91)
endif
! Convert y coordinate to depth below slab surface 
! Do this in the calling routine (func/funcbc)
! depth=userp(2,1)
! ydim = depth-y
ydim = -y
ilo = nint(ydim)
ihi = ilo+1
! Input files go to 200 km depth
!write(6,'(''interpolate'',f12.3,2i5,f12.3)') ydim,ilo,ihi,gdh1(ilo+1)
if (ydim<=200d0) then
   dy = ydim-ilo
   dt = gdh1(ihi+1)-gdh1(ilo+1)
   T_GDH1 = gdh1(ilo+1)+dt*dy
   T_GDH1 = T_GDH1 - adiabat(x,-y)
else
   T_GDH1 = 1421.5
endif

!count=count+1
!if (count>100) call instop

! write(6,'(''T_GDH1: '',3f9.3)') y,ydim,T_GDH1
        
end function T_GDH1
