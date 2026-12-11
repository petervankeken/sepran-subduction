program regularize
implicit none
real :: T1,P1,T2,P2,Plevel,dP,Tlevel
integer :: i,N

open(9,file='N.dat')
read(9,*) N
close(9)

Plevel=0.5
dP=0.1
i=1
read(5,*) T1,P1
do
   i=i+1
   if (i>N) exit
   read(5,*) T2,P2
   if (P2>Plevel) then
      ! interpolate
      Tlevel = T1 + (T2-T1)*(Plevel-P1)/(P2-P1)
      write(6,*) Tlevel,Plevel
      Plevel=Plevel+dP
      if (Plevel>3.5) exit
   endif
enddo


end program regularize
