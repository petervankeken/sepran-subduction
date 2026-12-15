! Program slabpaths2layer
! Convert coordinate system from (x,y) to (s,t). 
! t is positive above slab
! t below slab depends on sediment thickness
! PvK 080209
program slabpaths2layer
implicit none
integer :: i,type,SZtype,ic,nslabpath
real :: x,y,temp,P,s,t,sedthickness

open(9,file='nslabpaths.dat')
read(9,*) nslabpath
close(9)
open(9,file='SZ.sedthickness')
read(9,*) sedthickness
close(9)

do i=1,nslabpath
   read(5,*) x,y,temp,P,type,SZtype,ic,s
   if (ic.eq.98) then    
!     *** top of slab
      t=0
   else if (ic.lt.98) then
!     *** above slab
      t=(98-ic)-0.5
   else if (ic.eq.99) then
!     *** in sediments
      t = -0.5*sedthickness
   else if (ic.eq.100) then
      t = -sedthickness 
   else if (ic.ge.101) then
      t = -sedthickness - (ic-100) + 0.5
   endif  
   write(6,*) s,t,temp,P,type,SZtype,ic
enddo

end
