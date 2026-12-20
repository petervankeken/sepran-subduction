program convert_slabpath
implicit none
real,dimension(3):: coor1,coor2,T,P,s
real :: height,dx1,dy1,ds1,dx2,dy2,ds2,find_height,length,SZsedthickness
integer :: facies,ntot,SZsed
integer :: i,depth,ip,j,f
integer, dimension(3) :: ic,SZtype

open(9,file='slabpath.length')
read(9,*) ntot
close(9)
open(9,file='SZ.sediment')
read(9,*) SZsed
close(9)
open(9,file='SZ.sedthickness')
read(9,*) SZsedthickness
close(9)

read(5,*) coor1(1),coor2(1),T(1),P(1),ic(1),SZtype(1),s(1)
read(5,*) coor1(2),coor2(2),T(2),P(2),ic(2),SZtype(2),s(2)
ip=0
do i=2,ntot-2
   read(5,*) coor1(3),coor2(3),T(3),P(3),ic(3),SZtype(3),s(3)

   if (ic(1).eq.ic(2).and.ic(2).eq.ic(3)) then
      ! We are in the same layer; compute volume
      dx1 = coor1(1)-coor1(2)
      dy1 = coor2(1)-coor2(2)
      ds1 = sqrt(dx1*dx1+dy1*dy1)
      dx2 = coor1(3)-coor1(2)
      dy2 = coor2(3)-coor2(2)
      ds2 = sqrt(dx2*dx2+dy2*dy2)
      height = find_height(ic(2),SZsedthickness)
      length = 0.5*ds1+0.5*ds2
      ! from the top down: start with sediment; count how many layers with ip
      if (ic(2).eq.99) then
         facies = SZsed
      else if (ic(2).eq.98) then
         facies = -SZsed
      else if (ic(2).lt.98) then
         ! wedge mantle; 501 is first layer on top of sediments; 502 the next etc.
         facies = 500+98-ic(2)
      else if (ic(2).eq.100) then
         ! upper volcanics in top of the slab
         facies = -34
      else if (ic(2).eq.101) then
         ! upper volcanics
         facies = 34
      else if (ic(2).eq.102) then
         ! lower volcanics
         facies = 33
      else if (ic(2).le.103) then
         ! dikes
         facies = 32
      else if (ic(2).ge.104.and.ic(2).le.108) then
         ! gabbro 
         facies = 31
      else 
         ! upper mantle in slab; identify which layer (201=between 0-1 km)
         depth = ic(2)-108
         facies = 200+depth
      endif
      ! filter out the two lines at the top of slab and top of oceanic crust
      if (facies.gt.0.and.coor2(2).lt.-15.05.and.coor2(2).gt.-238) then
         ip=ip+1
         write(6,'(4f12.3,3i5,3f12.3)') coor1(2),coor2(2),T(2),P(2),facies,SZtype(2),ic(2),s(2),length,height
      endif
   endif ! in same layer

   ! shift to next point
   coor1(1)=coor1(2)
   coor1(2)=coor1(3)
   coor2(1)=coor2(2)
   coor2(2)=coor2(3)
   T(1)=T(2)
   T(2)=T(3)
   P(1)=P(2)
   P(2)=P(3)
   ic(1)=ic(2)
   ic(2)=ic(3)
   s(1)=s(2)
   s(2)=s(3)

enddo

open(9,file='slabpath.length')
write(9,*) ip
close(9)

end

real function find_height(ic,SZsedthickness)
implicit none
integer,intent(in) :: ic
real,intent(in) :: SZsedthickness
real :: H_UV=0.3, H_LV=0.3, H_dikes=1.4

if (ic.eq.99) then
   find_height = SZsedthickness
else if (ic.eq.101) then
   find_height = H_UV
else if (ic.eq.102) then
   find_height = H_LV
else if (ic.eq.103) then
   find_height = H_dikes
else
   find_height = 1d0
endif

end function find_height
