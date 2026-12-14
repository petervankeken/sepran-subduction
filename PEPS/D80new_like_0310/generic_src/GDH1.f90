! GDH1: From Stein and Stein, Nature 1992 with thermal parameters for
! mantle as
! in Syracuse et al. 2010, Wada and Wang, 2009.
! z in km, age in Myr.
real(kind=8) function GDH1(z,age)
implicit none
real(kind=8) :: z,age,x
! note: a in km
real(kind=8),parameter :: Cp=1250,a=95,Tm=1450.0,rhom=3300,k=3.1,dif=k/(rhom*Cp),v=0.01/(365.25*3600*24)
real(kind=8) :: beta,c,R,xa,za
real(kind=8),parameter :: pi=3.141592653,pi2=pi*pi
integer :: n,Nmax=100

if (z>95) then
   GDH1=Tm+0.3*(z-95)
   return
endif

x=10*age ! in m assuming 10 mm/yr
R=v*a*1e3/(2*dif) ! Peclet number (R??)
xa=x/a  ! normalized distance
za=z/a  ! normalized depth
GDH1=za
do n=1,Nmax
   c=2_8/(n*pi)
   beta=sqrt(R*R+n*n*pi2)-R
   GDH1=GDH1+c*exp(-beta*xa)*sin(n*pi*za)
enddo
GDH1=Tm*GDH1
! Above 95 km the solution contains adiabat
! Make sure entire solution stays below or at adiabat
GDH1=min(1421.5+0.3*z,GDH1)

end function GDH1
