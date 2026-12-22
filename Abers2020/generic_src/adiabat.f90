real(kind=8) function adiabat(x,y)
implicit none
real(kind=8) :: x,y
real(kind=8) :: topography,depth

depth = -y+topography(x)
adiabat = 0.3*depth

end function adiabat


! in GPa
real(kind=8) function get_pressure(depth,overriding_type,zmoho)
implicit none
real(kind=8) :: depth,dpdz40,dpdz,zmoho
integer overriding_type
parameter(dpdz40=0.03234,dpdz=dpdz40*2.7/3.3)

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
      get_pressure = zmoho*dpdz + (depth-zmoho)*dpdz40
   endif
else 
   write(6,*) 'PERROR(get_pressure): overriding_type <>1,2'
   write(6,*) overriding_type
   call instop
endif

end function get_pressure
