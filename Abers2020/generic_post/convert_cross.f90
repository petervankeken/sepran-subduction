program convert23
implicit none
real:: coor(2,101),T(101),P(101)
integer :: type(101),facies(101),ncross,SZtype,SZsed
integer :: i,icross,depth,ip,j

open(9,file='ncross.dat')
read(9,*) ncross
close(9)
open(9,file='SZ.sediment')
read(9,*) SZsed
close(9)

do icross=1,ncross
   ip=0
   do i=1,101
      read(5,*) coor(1,i),coor(2,i),T(i),P(i),facies(i),SZtype
      ! from the top down: start with sediment; count how many layers with ip
      if (facies(i).eq.4) then
         ip=ip+1
         facies(i) = SZsed
      else 
         ! j counts down in the slab below the sediments
         j=i-ip
         if (j.ge.1.and.j.le.4) then
            ! upper volcanics
            facies(i) = 34
         else if (j.le.6) then
            ! lower volcanics
            facies(i) = 33
         else if (j.le.20) then
            ! dikes
            facies(i) = 32
         else if (j.le.70) then
            ! gabbro 
            facies(i) = 31
         else 
            ! upper mantle in slab; identify which layer (201=between 0-1 km)
            depth = j-70-1
            facies(i) = 201+depth/10
         endif
      endif
      write(6,*) coor(1,i),coor(2,I),T(i),P(i),facies(i),SZtype
   enddo
enddo

end

