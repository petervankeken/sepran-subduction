program convert_slabpath
implicit none
real:: coor1,coor2,T,P,s
integer :: facies,ntot,SZtype,SZsed
integer :: i,depth,ip,j,f,ic

open(9,file='slabpath.length')
read(9,*) ntot
close(9)
open(9,file='SZ.sediment')
read(9,*) SZsed
close(9)

do i=1,ntot
   read(5,*) coor1,coor2,T,P,ic,SZtype,s
   ! from the top down: start with sediment; count how many layers with ip
   if (ic.eq.99.or.ic.eq.98) then
      facies = SZsed
   else if (ic.lt.98) then
      ! wedge mantle; 501 is first layer on top of sediments; 502 the next etc.
      facies = 500+98-ic
   else if (ic.eq.100) then
      ! upper volcanics
      facies = 34
   else if (ic.eq.101) then
      ! lower volcanics
      facies = 33
   else if (ic.le.102) then
      ! dikes
      facies = 32
   else if (ic.ge.103.and.ic.le.107) then
      ! gabbro 
      facies = 31
   else 
      ! upper mantle in slab; identify which layer (201=between 0-1 km)
      depth = ic-107
      facies = 200+depth
   endif
   write(6,*) coor1,coor2,T,P,facies,SZtype,ic,s
enddo

end

