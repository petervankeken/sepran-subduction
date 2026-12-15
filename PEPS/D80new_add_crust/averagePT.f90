program averagePT
implicit none

character(len=120) :: file1,file2
character(len=120) :: command
integer :: N,i,ip,count
real, allocatable :: PT(:,:),PT2(:)
real :: Pbottom,Ptop,Paverage,Taverage,sigma

read(5,'(a)') file1
write(command,'(''cat '',a,'' | wc -l > N.dat'')') file1(1:len_trim(file1))

call system(command)
open(9,file='N.dat')
read(9,*) N
close(9)

allocate(PT(2,N),PT2(N))
open(9,file=file1)
!write(6,*) N
do i=1,N
!  write(6,*) i
   read(9,*) PT(1,i),PT(2,i)
enddo

do ip=1,4
   Taverage=0
   Paverage=0
   Pbottom=(ip-1)
   Ptop=ip
   count=0
   PT2=0
   do i=1,N
      if (PT(2,i) >= Pbottom .and. PT(2,i) < Ptop) then
         count=count+1
         Taverage=Taverage+PT(1,i)
         Paverage=Paverage+PT(2,i)
         PT2(count) = PT(1,i)
      endif
    enddo
    if (count > 0) then
       Taverage=Taverage/count
       Paverage=Paverage/count
       sigma=-1
       if (count>1) then
          sigma=sqrt(sum((PT2(1:count)-Taverage)**2)/(count-1))
       endif
       write(6,'(3f12.1,i5,4f12.1)') Taverage,Paverage,(Pbottom+Ptop)/2,count, & 
         & Taverage+sigma,Taverage-sigma,Taverage+2*sigma,Taverage-2*sigma
    else
       write(6,'(3f12.1,i5,4f12.1)') -1e0,-1e0,(Pbottom+Ptop)/2,count,sigma,sigma
    endif
enddo
if (allocated(PT)) deallocate(PT)

end program averagePT

