program crossRT2layer
implicit none
real:: coor(2,101),T(101),P(101),H2O(101),V(3,101)
integer :: type(101),facies(101),ncross,SZtype
integer :: i,icross
real :: s(100)

open(9,file='ncross.dat')
read(9,*) ncross
close(9)
open(9,file='scross.dat')
do icross=1,ncross
  read(9,*) s(icross)
enddo

do icross=1,ncross
   do i=1,101
      read(5,*) coor(1,i),coor(2,i),T(i),P(i),type(i),SZtype
      write(6,*) s(icross),-(i-1)*0.1d0,T(i),P(i),type(i),SZtype
   enddo
enddo

end


