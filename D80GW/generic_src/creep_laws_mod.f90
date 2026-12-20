module creep_laws
implicit none
real(kind=8),parameter :: R=8.3145
contains

   real(kind=8) function edot_SH25(sigma,T)
   ! Shabtian & Hirth GRL 2025 for talc
   ! Eq (1): note p==1
   real(kind=8),intent(in) :: sigma,T
   real(kind=8), parameter :: A=exp(8.55),p=1,q=1.5,H=120e3,sigma_p=0.33e9,rmu=22e9,rn=2.0_8
   edot_SH25 = A*(sigma/rmu)**rn*exp(-H/R/T*(1.0_8-sigma/sigma_p)**q)
   end function edot_SH25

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

   ! Kameyama EPSL 1999 for wet Westerly granite
   ! Eq (7) + Table 1
   real(kind=8) function edot_CH83(sigma,T)
   real(kind=8),intent(in) :: sigma,T
   real(kind=8), parameter :: A=7.94e-16,E=1.41e5,rn=1.9

   edot_CH83 = A*exp(-E/R/T)*sigma**rn

   end function edot_CH83



   real(kind=8) function sigma_SH25(T,edot,sigma_min,sigma_max,eps)
   implicit none
   real(kind=8),intent(in) :: sigma_min,sigma_max,T,edot,eps
   integer :: niter
   integer, parameter :: nitermax=1000
   real(kind=8) :: xmin,xmax,fmin,fmax,dxrel,xhalf,fhalf
   
    ! start bisection
    niter=0
    xmin=sigma_min
    xmax=sigma_max
    fmin=edot_SH25(xmin,T)-edot
    fmax=edot_SH25(xmax,T)-edot
    dxrel=(xmax-xmin)/(xmin+xmax)
!   write(6,'(''    '',i5,5e15.5)') niter,xmin/1e6,xmax/1e6,fmin+edot,fmax+edot,dxrel
    if (fmin*fmax>0.0_8) then
       !write(6,*) 'error: initial interval does not straddle 0: ',edot,xmin,xmax,fmin,fmax
       if (fmin>fmax) then
          sigma_SH25=sigma_min
       else
          sigma_SH25=sigma_max
       endif
       return
    endif
    do
       niter=niter+1
       xhalf=xmin+(xmax-xmin)/2
       fhalf=edot_SH25(xhalf,T)-edot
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
   sigma_SH25=xmin+(xmax-xmin)/2
   
   end function sigma_SH25
 
 


end module creep_laws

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
