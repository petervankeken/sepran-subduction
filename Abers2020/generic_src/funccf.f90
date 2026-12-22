! ************************************************************* ! *     FUNCCF
! * 
! *     Specify values of coefficients as function of space.
! *     Used in  COEFFICIENTS, with FUNC=ICHOIS
! *
! *     Parameters:
! *       ICHOIS   i    Toggle between different options
! *       X,Y,Z    i    See funcbc
! *     
! *     Output
! *       ichoice=1: Heat production in crust of overriding plate.
! *   
! *           EXAMPLE:
! *                 Use averages from Rudnick & Fountain, 1995.
! *                 Upper crust: Q=1.8e-6 W/m^3   (Q'=0.720)
! *                 Middle crust: Q=1.02e-6 W/m^3 (Q'=0.408)
! *                 lower crust: Q=0.18e-6 W/m^3  (Q'=0.072)
! *       Non-dimensionalize heat production rate by 
! *         Q' = rQ, where r=h^2/k= 1e6/2.5 = 4e5 m^3/W
! *
! *     PvK 102200
! * 
! *    Pvk 053117: correct z1->z2.
! *************************************************************
real*8 function funccf(jchoice,x,y,z)
use control
use creep_laws
use sepmodulecons
implicit none
integer :: jchoice,ichoice
real(kind=8) :: x,y,z,func
real(kind=8) :: shear_gradient,shear_heating,depth,velocity_dim
real(kind=8) :: z2,z3,z4,H1,H2,H3,velocity_SI,sigma_n
real(kind=8) :: shear_heating_max_depth
real(kind=8) :: shear_heating_taper_distance,max_heating_depth
real(kind=8) :: trench_depth,topography,zmoho,fH2Op
real(kind=8) :: tauV,tauF,tau,get_pressure,Told,zd,pressure
real(kind=8) :: eps_sigma=1e-3,sigma_min,sigma_max,edot
integer :: crustal_layers,overriding_type,i_SZ
logical :: noskip,simple_pressure,abers2020=.true.

! For use with element 802 we need to skip increment in index to slabT
! every other step when assembling the rhsd vector but not when 
! providing output (see do_slabT)
simple_pressure=jchoice/10000==1
if (simple_pressure) then
   jchoice=jchoice-10000
endif
noskip=jchoice/1000==1
if (noskip) then
   ichoice=jchoice-1000
else
   ichoice=jchoice
endif

trench_depth = -topography(0d0)
velocity_dim=rlcons(1)
shear_heating=rlcons(7)
shear_gradient=rlcons(8)
crustal_layers=nint(rlcons(24))
z2 = rlcons(25)
z3 = rlcons(26)
z4 = rlcons(27)
overriding_type = incons(15)
zmoho = rlcons(26)

H1 = rlcons(28)
H2 = rlcons(29)
H3 = rlcons(30)

shear_heating_max_depth = rlcons(37)
shear_heating_taper_distance = rlcons(38)
max_heating_depth=shear_heating_max_depth+shear_heating_taper_distance

if (crustal_layers<2.or.crustal_layers>3) then
   write(6,*) 'PERROR(funccf): crustal_layers <> 2,3'
   write(6,*) 'crustal_layers = ',crustal_layers
   call instop
endif

funccf=0
if (ichoice==1) then
   funccf = 0
   if (y>=-z2) then
      funccf=H1
   else if (y>=-z3) then
      funccf=H2
   else if (y>=-z4.and.crustal_layers==3) then
      funccf=H3
   endif
   if (x<2) write(6,'(''H '',6f12.3)') H1,H2,-y,z2,z3,funccf

else if (ichoice == 2) then
   ! conductivity in those cases of extended continental crust
   if (y>-z3) then
      funccf=1
   else if (y>-z4.and.crustal_layers==3) then
      funccf=1
   else 
      funccf=1.24
   endif
else if (ichoice == 3) then
   ! density in those cases of extended continental crust
   if (y>-z3) then
      funccf=0.833333
   else if (y>-z4.and.crustal_layers==3) then
      funccf=0.833333
   else 
      funccf=1
   endif
else if (ichoice>=10.and.ichoice<100) then
   funccf = func(ichoice,x,y,z)
else if (ichoice==100) then
   ! depth dependent shear heating
   ! velocity_dim is in mm/yr
   velocity_SI = velocity_dim*0.001d0/(365*24*3600)
   depth = -y
   if (depth < shear_heating_max_depth) then
      ! stress is rho * g * depth in m
      ! sigma_n = 3300*10*(depth-trench_depth)*1e3
      ! start at z=0 similar to Wada and Wang 2009
      sigma_n = 3300*10*depth*1e3
      ! velocity_dim is in mm/yr
      funccf = shear_gradient*sigma_n*velocity_SI
   else if (depth > max_heating_depth) then
      funccf = 0
   else ! taper zone
      ! sigma_n = 3300*10*(shear_heating_max_depth-trench_depth)*1e3 ! 30 km depth
      ! start at z=0 similar to Wada and Wang 2009
      sigma_n = 3300*10*shear_heating_max_depth*1e3 ! 30 km depth
      funccf = shear_gradient*sigma_n*velocity_SI*((max_heating_depth+y)/shear_heating_taper_distance) 
             ! **(1d0/3) !  linear taper
   endif
   ! write(6,'(''shear heating: '',2e15.7)') depth,funccf
   ! non-dimensionalize: 11.26 is 0.029 W/m2 so
   funccf = funccf*11.26d0/0.029
   ! write(6,'(e15.7)') funccf     
else if (ichoice==111) then

   depth = -y
   if (depth<=40) then 
      funccf = shear_heating
   else
      funccf = shear_heating*(1.-(depth-40.)/20.)
   endif

else if (ichoice>=112 .and. ichoice <=112) then
   ! Sepran fails to look up temperature for line elements when using funcc1
   ! etc. so we have to do it the roundabout way
   ! Gao and Wang 2017 style brittle/viscous stress along the plate interface

   if (y<=-80) then
      funccf=0.0_8
      return
   endif
   if (.not.filled_slabT) then
      write(6,*) 'PERROR(funccf):: slabT needs to be filled before calling funccf with ichoice>=112'
      call instop
   endif
   ! ipslabT is initialized/reset by call to do_slabT(2)
   if (.not.skip_slabT.or.noskip) ipslabT=ipslabT+1
   if (ipslabT>1) skip_slabT=.not.skip_slabT
   if (ipslabT>nslabT) then
      write(6,*) 'PERROR(funccf) : ipslabT>nslabT'
      write(6,*) ipslabT,nslabT,skip_slabT
      write(6,*) 'x,y: ',x,y
      call instop
   endif
   if (nint(x).ne.nint(slabT(1,ipslabT))) then
      write(6,*) 'PERROR(funccf): slabT lookup mechanism failed'
      write(6,*) 'x: ',nint(x),nint(slabT(1,ipslabT)),x,slabT(1,ipslabT)
      write(6,*) 'ipslabT: ',ipslabT,skip_slabT
      call instop
   endif
   Told=slabT(3,ipslabT)
   if (simple_pressure) then
      pressure=-2800*y*1e3*9.8 ! in Pa
   else
      depth=-y+topography(x)
      pressure=get_pressure(depth,overriding_type,zmoho)*1e9 ! get_pressure is in GPa
   endif

   ! figure out what creep law we use along this segment
   zd=-slabT(2,ipslabT)*1e3
   i_SZ=1
   if (zd>z_tau_SZ(1)) then
      i_SZ=2
   endif
   ! find sigma_n (in Pa)
   if (rotate_stress) then
      sigma_n=pressure/(1-muprime_SZ(i_SZ)) 
   else
      sigma_n=pressure ! maybe not correct
   endif
!  write(6,*) 'sigma_n: ',sigma_n,pressure,muprime_SZ(1:2),rotate_stress
   ! frictional stress in Pa
   tauF=muprime_SZ(i_SZ)*sigma_n

   if (Qz_S15) then

      ! note aH2O=1
!     tauV=0.5*sigma_Qz_S15(edotn_SZ(i_SZ),Told+273.15_8,pressure,1.0e0_8)
      sigma_min=1e5
      sigma_max=300e6 ! should be under Peierls stress 
      ! make sure to estimate tauV to be bracketed
      tauV = (sigma_min+sigma_max)*0.5_8
      edot = edotn_SZ(i_SZ)
      call sigma_from_edot(edot_Qz_S15,Told+273.15_8,pressure,1.0_8,edot,tauV,sigma_min,sigma_max,eps_sigma)

   else ! build up viscous stress for generic expression

     ! prefactor
     tauV=1e6*An_SZ(i_SZ)
     ! Arrhenius term
     tauV=tauV*exp((E_SZ(i_SZ)+pressure*V_SZ(i_SZ))/(n_SZ(i_SZ)*gas_constant*(Told+273.15)))
     ! strainrate term
     tauV=tauV*edotn_SZ(i_SZ)
     ! water fugacity term
     if (r_SZ(i_SZ)>1e-6) then
        tauV=tauV*fH2Op(pressure,Told)**(-r_SZ(i_SZ)/n_SZ(i_SZ))
     endif
     ! limit tauV just in case
    !  tauV=min(1e20,tauV)
 
     if (f_IW19(i_SZ)>1e-6) tauV=f_IW19(i_SZ)*tauV

     if (rotate_stress.or.abers2020) tauV=tauV/2
   endif


   if (GW2017) then
      ! use Gao and Wang tanh averaging
      tau=tauV*tanh(tauF/tauV)
   else 
      ! use geometric mean
      tau = 1.0_8/(1.0_8/tauF+1.0_8/tauV)
   endif
   ! note tau is in Pa
   funccf=tau*slab_velocity_SI

   if (nint(y*1e3)==-35000) then
      write(6,'(''funccf112: '',e15.7,i5,10e15.7,:)') zd,i_SZ,Told,sigma_n,pressure,tauF,tauV,tau,funccf
   endif
!  write(6,*) muprime_SZ(i_SZ),muprime_SZ(i_SZ)*sigma_n
   ! non-dimensionalize: 11.26 is 0.029 W/m2 so
   funccf = funccf*11.26d0/0.029
!  write(6,'(3x,e15.7)') funccf
!  write(6,'(''funccf: '',i5,2f12.3,L2,f12.3)') ipslabT,x,y,skip_slabT,funccf
endif


return
end function funccf
        
! water fugacity at saturation from Shinevar et al., GRL, 2015
real(kind=8) function fH2Op(P,T)
use control
implicit none
real(kind=8),intent(in) :: P,T ! P in Pa, T in C
real(kind=8) :: numer,denom

numer=31280_8-2.009e-5*P
denom=gas_constant*(T+273.15)
!if (denom<1e-9) then
!   fH2O=666
!else
fH2Op=5521*exp(-numer/denom)
!endif
!fH2O=numer
end function fH2Op
