real(kind=8) function adiabat(x,z)
implicit none
real(kind=8) :: x,z,topography

!adiabat=0
adiabat=0.3*(z+topography(x))

end function adiabat


real(kind=8) function get_pressure(x,z,overriding_type,zmoho)
implicit none
real(kind=8) :: x,z,zmoho,depth,topography
integer :: overriding_type
real(kind=8),parameter :: dpdz40=0.032373,dpdz=dpdz40*2.75/3.3

depth=z+topography(x)
if (overriding_type.eq.2) then
!  oceanic plate on top
   if (depth.lt.7) then
      get_pressure = depth*dpdz
   else
      get_pressure = 7*dpdz + (depth-7)*dpdz40
   endif
else if (overriding_type.eq.1) then
   if (depth.lt.zmoho) then
      get_pressure = depth*dpdz
   else
      get_pressure = (zmoho+topography(x))*dpdz + (z-zmoho)*dpdz40
   endif
else 
   write(6,*) 'PERROR(get_pressure): overriding_type <>1,2'
   write(6,*) overriding_type
   call instop
endif

end function get_pressure

real(kind=8) function topography(x)
use control
implicit none
real(kind=8) :: xcoast,xtrench,trench_depth,x
logical :: first
save first
data first/.true./

xcoast=userp(2*27-1)
xtrench=userp(1)
trench_depth=userp(2)
!write(6,*) 'xtrench: ',xtrench,trench_depth,xcoast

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
