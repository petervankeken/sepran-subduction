! get slab top and Moho T at regular depths 15 (5) 70
program interpolate
implicit none
integer :: status
real(kind=8) :: znext,dz,z1,z2,T1,T2,z,T
znext=-15
dz=-5
read(5,*) z1,T1
do
   read(5,*,iostat=status) z2,T2
   if (z2<znext) then
      z=znext  
      T=T1+(z-z1)/(z2-z1)*(T2-T1)
      write(6,*) z,T
      znext=znext+dz
   endif
   if (status<0) exit
   z1=z2
   T1=T2
enddo
end program interpolate

