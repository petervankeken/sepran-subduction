program crossRT2layer
implicit none
real:: coor(2,101),T(101),P(101),H2O(101),V(3,101)
integer :: type(101),facies(101),ncross,SZtype,layer
integer :: i,icross,layer

open(9,file='ncross.dat')
read(9,*) ncross
close(9)

do icross=1,ncross
   do i=1,101
      read(5,*) coor(1,i),coor(2,i),T(i),P(i),type(i),SZtype,layer
      if (type(i).ge.501) then
         y = 0.5 + (type-501)
      else if (type(i).ge.201) then
         y = -7.5 - (type(i)-201
      else if (type(i).ge.40).and.type(i).le.46) then
         y = -0.1
      else if (type(i).eq.34) then
         y = -0.3
      else if (type(i).eq.33) then
         y = -0.5
      else if (type(i).eq.32) then
         y = -1.5
      else if (type(i).eq.31) then
         y 
      else if (type(i).eq.102) then
 
      write(6,*) (icross-1)*25d0,-(i-1)*0.1d0,T(i),P(i),type(i),SZtype
   enddo
enddo

end


