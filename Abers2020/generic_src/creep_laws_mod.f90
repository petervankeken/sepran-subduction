! creep "laws" updated following discussions with Hannah Shabtian and Greg Hirth
! In general:
!    edot_XXX(sigma,T[,P[,a_H2O]]])
!        sigma - differential stressa (Pa)
!        T     - absolute temperature (K)
!        P     - pressure (Pa)
!        a_H2O - prefactor in [0,1] in Shrinevar 2015 water fugacity fH2O
!        XXX:
!          SH25
!          Chl_SH26
!          BH22
!          K99
!          CH83
!          Qz_S15
!          serp_H07_exp
!          serp_H07
!       XXX_lin: linearized version for comparison with literature 

!    sigma_from_edot(func_edot,T,P,a_H2O,edot,sigma,sigma_min,sigma_max,eps)
!      ! find sigma for edot, T, [P, aH2O] for func_edot (e.g., edot_SH25) 
!      ! using [sigma_min,sigma_max] as initial bounds for bisection and eps as tolerance
!
! PvK October 2026
module creep_laws
implicit none
real(kind=8),parameter :: R=8.3145
contains

   real(kind=8) function edot_Chl_SH26(sigma,T,P,a_H2O)
   implicit none
   ! Shabtian & Hirth 2026 for chlorite
   ! Eq (1): note p==1
   ! from HS Dec 2026:
   !   mu = 46.54;  % shear modulus [GPa]
   !   A = exp(24.03)/(mu^2); %prefactor (with shear modulus)
   !   Ea = 201581.54; % activation energy [J/mol]
   !   sigma_p = 1.48; % peierls stress [GPa]
   !   p = 1;
   !   q = 1.77;
   real(kind=8),intent(in) :: sigma,T,P,a_H2O
   real(kind=8), parameter :: A=exp(24.03),pp=1,q=1.7_8,H=201581.54,sigma_p=1.48e9,rmu=46.54e9,rn=2.0_8
   real(kind=8) :: sigma_capped
   sigma_capped = min(sigma,sigma_p*0.9)
   edot_Chl_SH26 = A*(sigma/rmu)**rn*exp(-H/R/T*(1.0_8-sigma_capped/sigma_p)**q)
   end function edot_chl_SH26

   real(kind=8) function edot_SH25(sigma,T,P,a_H2O)
   implicit none
   ! Shabtian & Hirth GRL 2025 for talc
   ! Eq (1): note p==1
   real(kind=8),intent(in) :: sigma,T,P,a_H2O
   real(kind=8), parameter :: A=exp(8.55),pp=1,q=1.5_8,H=120e3,sigma_p=0.33e9,rmu=22e9,rn=2.0_8
   edot_SH25 = A*(sigma/rmu)**rn*exp(-H/R/T*(1.0_8-sigma/sigma_p)**q)
   end function edot_SH25

   ! Burdette & Hirth JGR 2022 for antigorite
   ! Eq (1): note p==1
   real(kind=8) function edot_BH22(sigma,T,P,a_H2O)
   implicit none
   real(kind=8),intent(in) :: sigma,T,P,a_H2O
   real(kind=8), parameter :: A=exp(-0.624),pp=1,q=1.18_8,H=86.3e3,sigma_p=2.42e9,rmu=35e9,rn=2.0_8
   edot_BH22 = A*(sigma/rmu)**rn*exp(-H/R/T*(1.0_8-sigma/sigma_p)**q)
   end function edot_BH22


   subroutine sigma_from_edot(func_edot,T,P,a_H2O,edot,sigma,sigma_min,sigma_max,eps)
   implicit none
   real(kind=8),intent(in) :: sigma_min,sigma_max,T,P,a_H2O,edot,eps
   real(kind=8),intent(out) :: sigma
   interface 
     real(kind=8) function func_edot(sigma,T,P,a_H2O)
        real(kind=8),intent(in) :: sigma,T,P,a_H2O
     end function func_edot
   end interface
   integer :: niter
   integer, parameter :: nitermax=1000
   real(kind=8) :: xmin,xmax,fmin,fmax,dxrel,xhalf,fhalf
   
    ! start bisection
    niter=0
    xmin=sigma_min
    xmax=sigma_max
    fmin=func_edot(xmin,T,P,a_H2O)-edot
    fmax=func_edot(xmax,T,P,a_H2O)-edot
    dxrel=(xmax-xmin)/(xmin+xmax)
    write(6,'(''    '',i5,5e15.5)') niter,xmin/1e6,xmax/1e6,fmin+edot,fmax+edot,dxrel
    if (fmin*fmax>0.0_8) then
       write(6,*) 'error: initial interval does not straddle 0: ',edot,xmin,xmax,fmin,fmax
       if (fmin>fmax) then
          sigma=sigma_min
       else
          sigma=sigma_max
       endif
       return
    endif
    do
       niter=niter+1
       xhalf=xmin+(xmax-xmin)/2
       fhalf=func_edot(xhalf,T,P,a_H2O)-edot
       if (fhalf*fmin<=0.0_8) then
          ! zero is in left interval
          xmax=xhalf
          fmax=fhalf
       else
          xmin=xhalf
          fmin=fhalf
       endif
       dxrel=(xmax-xmin)/(xmin+xmax)
   !   write(6,'(''    '',i5,5e15.5)') niter,xmin/1e6,xmax/1e6,fmin+edot,fmax+edot,dxrel
       if (dxrel < eps .or. niter>nitermax) exit
   enddo
   sigma=xmin+(xmax-xmin)/2
   
   end subroutine sigma_from_edot

   ! Kameyama EPSL 1999 for dry olivine
   ! Eq (7) + Table 1
   real(kind=8) function edot_K99(sigma,T)
   real(kind=8),intent(in) :: sigma,T
   real(kind=8), parameter :: A_p=5.7e11,E_p=5.4e5,sigma_p=8.5e9,q=2,gamma=0.1

   edot_K99 = A_p*exp(-E_p/R/T*(1.0_8-sigma/sigma_p)**q)

   end function edot_K99

   real(kind=8) function edot_K99_lin(sigma,T)
   real(kind=8),intent(in) :: sigma,T
   real(kind=8), parameter :: A_p=5.7e11,E_p=5.4e5,sigma_p=8.5e9,q=2,gamma=0.1
   real(kind=8) :: s

   s=(E_p/R/T)*(1-gamma)**(q-1)*q*gamma
   edot_K99_lin = A_p*exp(-E_p/R/T*(1-gamma)**q) * (sigma/gamma/sigma_p)**s

   end function edot_K99_lin

   ! d edot / d sigma (straightforward, see K99 A3).
   real(kind=8) function dedot_dsigma_K99(sigma,T)
   real(kind=8),intent(in) :: sigma,T
   real(kind=8), parameter :: A_p=5.7e11,E_p=5.4e5,sigma_p=8.5e9,q=2,gamma=0.1
   real(kind=8) :: edot_K99_h

   edot_K99_h = A_p*exp(-E_p/R/T*(1.0_8-sigma/sigma_p)**q)
   dedot_dsigma_K99 = edot_K99_h*E_p/R/T*(q/sigma_p)*(1.0_8-sigma/sigma_p)

   end function dedot_dsigma_K99



   ! Carter & Hansen 1983 for wet Westerly granite
   ! Eq (7) + Table 1
   real(kind=8) function edot_CH83(sigma,T,P,a_H2O)
   real(kind=8),intent(in) :: sigma,T,P,a_H2O
   real(kind=8), parameter :: A=7.94e-16,E=1.41e5,rn=1.9

   edot_CH83 = A*exp(-E/R/T)*sigma**rn

   end function edot_CH83

 
   real(kind=8) function edot_SH25_lin(sigma,T)
   ! Shabtian & Hirth GRL 2025 for talc; linearized following Fildes&Billen 2025 S9
   ! Eq (1): note p==1
   real(kind=8),intent(in) :: sigma,T
   real(kind=8), parameter :: A=exp(8.55),p=1,q=1.5,H=120e3,sigma_p=0.33e9,rmu=22e9,sig_ref=40e6,rn=2.0_8
   real(kind=8) :: s,gamma,A_p,Aterm,expterm

   gamma=sig_ref/sigma_p
   s=(H/R/T)*p*q*(1.0_8-gamma**p)**(q-1.0_8)*gamma**p
   A_p=A/(rmu**rn) ! split out (1/rmu)^2

   edot_SH25_lin = A_p * (gamma*sigma_P)**rn * exp(-H/R/T*(1.0_8-gamma**p)**q) * (sigma/gamma/sigma_p)**(s+rn)

   end function edot_SH25_lin

!  water fugacity following shinevar et al., 2015
   real(kind=8) function fH2O(T,P,a_H2O)
   implicit none
   real(kind=8),intent(in) :: T,P,a_H2O
   real(kind=8), parameter :: A1=5521e6,A2=31.28e3,A3=-2.009e-5

   fH2O=a_H2O*A1*exp(-(A2+P*A3)/(R*T))  ! in Pa

   end function fH2O

!  creep of wet quart (Hirth et al. 2001; updated in Shrinevar et al., 2015)
   real(kind=8) function edot_Qz_S15(sigma,T,P,a_H2O)
   implicit none
   real(kind=8),intent(in) :: sigma,T,P,a_H2O
   ! Note A is in 1/s*MPa^(-r-n) so convert sigma and fH2O to MPa
   real(kind=8),parameter :: A=6.31e-12,rn=4.0_8,rH2O=1.0_8, Q=135e3,V=0.0_8
 
   edot_Qz_S15 = A * (fH2O(T,P,a_H2O)*1e-6)**rH2O * (sigma*1e-6)**rn * exp(-(Q+P*V)/(R*T) )

   end function edot_Qz_S15

   real(kind=8) function sigma_Qz_S15(edot,T,P,a_H2O)
   implicit none
   real(kind=8),intent(in) :: edot,T,P,a_H2O
   real(kind=8),parameter :: A=6.31e-12,rn=4.0_8,rH2O=1.0_8, Q=135e3,V=0.0_8
 
   ! Note A is in 1/s*MPa^(-r-n) so convert sigma and fH2O to MPa
   sigma_Qz_S15=A**(-1.0_8/rn) * (fH2O(T,P,a_H2O)*1e-6)**(-rH2O/rn) * edot**(1.0_8/rn) * exp((Q+P*V)/(rn*R*T) )
   ! convert to Pa
   sigma_Qz_S15=1e6*sigma_Qz_S15

   end function sigma_Qz_S15

   ! Hilairet et al., Science, 2007. Exponential law from their Table 1
   real(kind=8) function edot_serp_H07_exp(sigma,T,P,a_H2O)
   implicit none
   real(kind=8),intent(in) :: sigma,T,P,a_H2O
   real(kind=8), parameter :: A_p=9.8e-4,pp=1,q=2.0_8,E_p=59.9e3,sigma_p=1.97e9
   real(kind=8) :: sigma_capped
   sigma_capped = min(sigma,sigma_p*0.9)
   edot_serp_H07_exp = A_p * exp(-E_p/R/T*(1.0_8-sigma_capped/sigma_p)**q)
   end function edot_serp_H07_exp

   ! Hilairet et al., Science, 2007. Dislocation creep law from their Table 1
   real(kind=8) function edot_serp_H07(sigma,T,P,a_H2O)
   implicit none
   real(kind=8),intent(in) :: sigma,T,P,a_H2O
   ! Note A is in 1/s*MPa^(-r-n) so convert sigma and fH2O to MPa
   real(kind=8),parameter :: A=2.82e-15,rn=3.8_8,rH2O=0.0_8, Q=8.9e3,V=3.2e-6_8
 
   !edot_Qz_S15 = A * (fH2O(T,P,a_H2O)*1e-6)**rH2O * (sigma*1e-6)**rn * exp(-(Q+P*V)/(R*T) )
   edot_serp_H07 = A * (sigma*1e-6)**rn * exp(-(Q+P*V)/(R*T) )

   end function edot_serp_H07


   

end module creep_laws

! obsolete stuff
!   real(kind=8) function sigma_SH25(T,edot,sigma_min,sigma_max,eps)
!   implicit none
!   real(kind=8),intent(in) :: sigma_min,sigma_max,T,edot,eps
!   integer :: niter
!   integer, parameter :: nitermax=1000
!   real(kind=8) :: xmin,xmax,fmin,fmax,dxrel,xhalf,fhalf
!   
!    ! start bisection
!    niter=0
!    xmin=sigma_min
!    xmax=sigma_max
!    fmin=edot_SH25(xmin,T)-edot
!    fmax=edot_SH25(xmax,T)-edot
!    dxrel=(xmax-xmin)/(xmin+xmax)
!!   write(6,'(''    '',i5,5e15.5)') niter,xmin/1e6,xmax/1e6,fmin+edot,fmax+edot,dxrel
!    if (fmin*fmax>0.0_8) then
!       !write(6,*) 'error: initial interval does not straddle 0: ',edot,xmin,xmax,fmin,fmax
!       if (fmin>fmax) then
!          sigma_SH25=sigma_min
!       else
!          sigma_SH25=sigma_max
!       endif
!       return
!    endif
!    do
!       niter=niter+1
!       xhalf=xmin+(xmax-xmin)/2
!       fhalf=edot_SH25(xhalf,T)-edot
!       if (fhalf*fmin<=0.0_8) then
!          ! zero is in left interval
!          xmax=xhalf
!          fmax=fhalf
!       else
!          xmin=xhalf
!          fmin=fhalf
!       endif
!       dxrel=(xmax-xmin)/(xmin+xmax)
!   !   write(6,'(''    '',i5,5e15.5)') niter,xmin/1e6,xmax/1e6,fmin+edot,fmax+edot,dxrel
!       if (dxrel < eps .or. niter>nitermax) exit
!   enddo
!   sigma_SH25=xmin+(xmax-xmin)/2
!   
!   end function sigma_SH25

! MATLAB from Geoff Abers 11/17/2026
!! function tauout = peierlsinv(T_C, gamdot)
!! % Approximate inverse equation from Fidles & Billen 2025, derived from!! % Kameyama et al 1999
!! A = exp(8.55); % pre-exponential; 1/s?
!! H = 120000.;  %J/mol
!! sig_P = 0.33E9; % Pa, Peierls Stress
!! q = 1.5;   % pwr exponent
!!p = 1.0;   % other exponent
!!n = 2.0;   % first stress exponent
!!R = 8.3145;  % SI, gas constant
!!G = 22E9;   % Pa; shear modulus
!!
!!% Approx reference stress in middle somewhere
!!>>sigref = 40E6; 
!!
!!>>T = T_C + 273.15;
!!gam = sigref/sig_P;  % gam in FB25
!!s = (H./R./T) * p*q*(1-gam^p)^(q-1) * gam^p;  % intermediate variable
!!
!!A1 = A/(G^2);  % in right form
!!Aterm = (A1*(gam*sig_P)^n).^(1./(s+n));
!!expfac = (1-gam^p)^q./(s+n);
!!
!!tau = gam.*sig_P./Aterm .*exp(H./R./T.*expfac).*gamdot.^(1./(s+n));
!!
!!tauout = tau*1E-6;
!!
