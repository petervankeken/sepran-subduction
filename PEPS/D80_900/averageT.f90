program averageT
implicit none
integer, parameter :: NT=12,NSZ=56
real(kind=8) :: T(NT,NSZ),avT(NT)
integer :: it,isz
character(len=120) :: string

open(9,file='top_oc.all')
do isz=1,NSZ
   read(9,'(a)') string
   do it=1,NT
      read(9,*) T(it,isz)
   enddo
enddo

do it=1,NT
   avT(it) = sum(T(it,1:NSZ))/NSZ
   write(6,'(i5,f12.3)') it,avT(it)
enddo

end program averageT
