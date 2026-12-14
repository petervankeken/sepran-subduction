! *************************************************************
! *   FNV003
! *   Function used to specify viscosity in Gaussian points
! *
! *   Called when MODELV=103 is specified for Stokes elements.
! * 
! *   Parameters
! *       X,Y,Z  i  coordinates of local point
! *       U,V,W  i  velocity components in local point
! *       SECINV i  square of the second invariant of strain rate
! *                 tensor (II in SP Chapter 7)
! *       NUMOLD i  Number of old vectors stored in UOLD
! *       MAXUNK i  Maximum number of unknowns in UOLD
! *       UOLD   i  Array containing old solution values in this point
! *
! *   Output depends on ITYPV (SCALAR 12)
! *
! *   ITYPV=2
! *       Viscosity is temperature dependent. temperature is stored
! *       in UOLD(1).
! *       This implementation: Ol diffusion creep 
! *   ITYPV=4
! *       Viscosity is temperature and strain rate dependent.
! *       Temperature is stored in UOLD(1), strainrate is sqrt(secinv)
! *       Creep law follows Karato & Wu, 1993.
! *
! *       .          -n                      n-1
! *       e   = Ak mu   exp[-(E+pV)/RT] sigma     sigma
! *        ij                                          ij
! * 
! *       or
! *               -1/n                    . (1-n)/n
! *       eta = Ak     mu exp[(E+pV)/nRT] e
! *
! *       where Ak=3.5e22 s-1, mu=80 GPa, E=540e3 J/mol, n=3.5
! *
! *       for V=0 this translates to
! *                                       . -0.7143
! *       eta = 28968.6 exp [ 18557.3/T ] e
! *
! *       strain rate scales as 1/s or kappa/h^2 = 6e-13 
! *            (using k=2.5, rho=3300, cp=1250, h=1000)
! *       so dimensional edot = model edot * 6e-13
! *
! *   PvK 111400
! *************************************************************
real*8 function fnv003(x,y,z,u,v,w,secinv,numold,maxunk,uold)
use sepmodulecons
use control
implicit none
real(kind=8) :: x,y,z,u,v,w,secinv
integer numold,maxunk
real(kind=8) :: uold(numold, maxunk),temp,fnv003_inv
integer :: myifirst,itypv0_first,itypv
real(kind=8) :: temp_slab,prefac,viscosity_variation,eactetc,viscosity,b_eta
real(kind=8) :: npower,Eact,A0tje,T_a,strain_power,pressure,Vact,secsqrt2,adiabat,invn
save myifirst,itypv0_first
data myifirst,itypv0_first/0,0/

!temp_slab = rlcons(5)
temp_slab=1421.5
itypv=nint(scalars(12))
b_eta=rlcons(37)
temp=uold(2,1)
temp=min(temp,temp_slab)
temp=max(temp,0.0_8)
temp = temp + adiabat(x,-y)
   
 
if (temp_slab<=0) then
   write(6,*) 'PERROR(fnv003): temp_slab <= 0'
   write(6,*) 'set temp_slab (rlcon(5))'
   write(6,*) 'before using this function'
   call instop
endif
if (itypv.eq.0) then
   if (itypv0_first==0) then
      write(6,*) 'isoviscous'
      itypv0_first=1
   endif
   fnv003 = 1d0
   return
endif
if (itypv == 1) then
   ! depth dependent viscosity
   ! increase viscosity from 1 at surface to vis_var at 300 km
   !viscosity_variation = rlcons(37)
   viscosity_variation=1
   if (viscosity_variation == 0) then 
      write(6,*) 'fix viscosity_variation rlcons37'
      call instop 
   endif
   fnv003=1d0
   if (abs(y)>200) fnv003=viscosity_variation
   ! fnv003 = 1d0+1d0*viscosity_variation*abs(y)/300d0
   write(6,*) 'z, fnv003: ',y,fnv003
   return
endif

if (itypv==3) then
   temp=uold(2,1)
   fnv003=exp(-b_eta*temp/1450)
   return
endif

if (itypv/=2.and.itypv/=4) then
   write(6,*) 'PERROR(fnv003): itypv has wrong value'
   write(6,*) 'itypv = ',itypv
   write(6,*) 'This should be 0,2 or 4'
   write(6,*) 'Check scalars(12)'
   call instop
endif

fnv003=1d0

 
if (itypv==2) then
   ! Temperature dependent viscosity
   if (myifirst.eq.0) then
      write(6,'(''ETA(T)'')') 
      myifirst=1
   endif
 
   ! Mind: R = 8.3154 kJ/(mol K)
 
   ! Old rheology E_activation = 81 kJ/mol; T_ref=1400 C
 
   ! fnv003 = exp(-6.907755279*temp/temp_slab)
 
   ! New rheology E_activation= 335 kJ/mol; T_ref=1200 C
   ! (Olivine, diffusion creep)
   !  prefac = exp(-335d3/(8.3154d0*(1200d0+273d0)))
   prefac=1.3204345d-12
 
   ! eta = prefac*exp(335d3/(8.3154d0*(temp+273d0)))
  
   fnv003 = prefac*exp(40.286697d3/(temp+273d0))
 
   ! Cutoff for viscosity (upper bound):
 
   fnv003 = min(fnv003,1d4)
 
else if (itypv==4) then

   ! non-Newtonian, dislocation creep
   if (myifirst.eq.0) then
      write(6,'(''ETA(T,edot)'')') 
      write(6,*) 'maxunk, numold: ',maxunk,numold
      write(6,*) 'uold, secinv: ',uold(2,1),secinv
      myifirst=1
   endif

!  write(6,*) 'temp: ',temp,secinv

   npower=3.5d0
   Eact=540d3
   A0tje = 28968.6d0
   Vact=0d0
   secsqrt2 = sqrt(secinv)
!  write(6,*) 'secsqrt2',secsqrt2
   ! note that Sepran's definition of strain rate is two times
   ! that common in geological applications. This is important
   ! in defining the stress-dependent rheology!
   secsqrt2 = 0.5d0*secsqrt2
!  write(6,*) 'secsqrt2: ',secsqrt2
!  write(6,*) npower,E,R,A0,Vact
!  write(6,*) 
   secsqrt2 = secsqrt2*7.272e-13_8
!  write(6,*) 'secsqrt2: ',secsqrt2
   invn=(1.0_8-npower)*1.0_8/npower
!  write(6,*) 'invn: ',invn
   if (secsqrt2>1e-20_8) then
      secsqrt2 = secsqrt2**invn
   else
      secsqrt2 = 1e-20_8
   endif
!  write(6,*) 'secsqrt2: ',secsqrt2
   strain_power = secsqrt2
   T_a = temp+273d0
   pressure=0
!  write(6,*) 'strain_power: ',strain_power,T_a,npower*gas_constant*T_a,Eact,pressure*Vact
   eactetc=(Eact+pressure*Vact)/(npower*gas_constant*T_a)
!  write(6,*) 'eact etc: ',eactetc
!  write(6,*) exp(19.9126426_8)
!  write(6,*) dexp(eactetc)
   viscosity=exp(eactetc)
!  write(6,*) 'fnv003-1: ',viscosity
   viscosity= A0tje*viscosity
!  write(6,*) 'fnv003-1: ',viscosity
   viscosity= viscosity*strain_power
!  write(6,*) 'fnv003-2: ',viscosity
   viscosity= viscosity/1e21
!  write(6,*) 'fnv003-2: ',viscosity
   fnv003_inv = 1d0/viscosity+ 1d-4
!  write(6,*) 'fnv003-3: ',fnv003_inv
   fnv003 = 1d0/fnv003_inv
!  write(6,*) 'fnv003-4: ',fnv003
 
!          if (x.gt.490) then
!             write(6,'(''eta: '',6e12.3)') x,y,secsqrt2,strain_power,T_a,fnv003
!          endif

endif
!fnv003=max(fnv003,1d-3)
!fnv003=min(fnv003,1d4)

if (fnv003<=0) then
   write(6,*) 'PERROR(fnv003): viscosity <= 0'
   write(6,*) 'x,y,z: ',x,y,z
   write(6,*) 'temp : ',temp
   write(6,*) 'secinv: ',secinv
   write(6,*) 'itypv:  ',itypv
   write(6,*) 'fnv003: ',fnv003
endif

end function fnv003

