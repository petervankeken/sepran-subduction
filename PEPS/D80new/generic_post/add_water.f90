program add_water
implicit none
real :: s(101),t(101),p,temp,H2O(101)
integer :: i,j,ic(101),k,N,itype,SZtype
real :: H2Otot(4,100),H2Otot2,H2OtotN

open(9,file='ncross.dat')
read(9,*) SZtype,N
close(9)
do k=1,N
   do j=1,101
      read(5,*) s(j),t(j),ic(j),p,temp,H2O(j)
   enddo

!  Total water contents (in % per km per km)
!  1 = for all 10 km hydrated at start
!  2 = for seds + OC hydrated at start
!  3 = for seds + upper OC hydrated at start
   H2Otot(1,k) = 0e0
   H2Otot(2,k) = 0e0
   H2Otot(3,k) = 0e0
   H2Otot(4,k) = 0e0
   do j=1,101
      if (ic(j).gt.10) then
         itype = 4
      else 
         itype = ic(j)
      endif
      H2Otot(itype,k)=H2Otot(itype,k)+0.001*H2O(j)
!     if (k.eq.N) write(6,*) ic(j),itype,H2Otot(itype,k)
   enddo
enddo

open(9,file='H2O_out.dat')
do k=1,N
   write(9,*) H2Otot(1,k),H2Otot(2,k),H2Otot(3,k),H2Otot(4,k)
enddo
close(9)
H2Otot2=0
H2OtotN=0
write(6,'(i5,$)') SZtype
do i=4,1,-1
   H2Otot2 = H2Otot2 +H2Otot(i,2)
   H2OtotN = H2OtotN + H2Otot(i,N)
   if (H2Otot2.ne.0e0) then
      write(6,'(f8.3,$)') H2OtotN/H2Otot2*100
   else
      write(6,'(f8.3,$)') 0e0
   endif   
enddo
write(6,*)

end
