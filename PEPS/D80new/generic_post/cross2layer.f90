program cross2layer
implicit none
real:: coor(2,101),T(101),P(101),H2O(101),V(3,101)
integer :: type(101),facies(101),ncross
integer :: i,icross

open(9,file='ncross.dat')
read(9,*) ncross
close(9)

do icross=1,ncross
   do i=1,101
      read(5,*) coor(1,i),coor(2,i),type(i),P(i),T(i),H2O(i),V(1,i),V(2,i),V(3,i),facies(i)
      write(6,*) (icross-1)*25d0,-(i-1)*0.1d0,type(i),P(i),T(i),H2O(i),V(1,i),V(2,i),V(3,i),facies(i)
   enddo
enddo

end


