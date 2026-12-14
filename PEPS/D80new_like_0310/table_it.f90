program table_it
implicit none
integer, parameter :: Nmax=1000,kmax=7
real :: coor1(2,Nmax), temp1(Nmax), coor2(2,Nmax), temp2(Nmax)
real :: zd(kmax)
integer :: i,k,N1,N2,ik1(kmax),ik2(kmax)
character(len=200) :: in1,in2

zd = (/ 30, 25, 40, 80, 100, 175, 200 /)
ik1=-1
ik2=-1

read(5,'(a)') in1
read(5,'(a)') in2
read(5,*) N1
read(5,*) N2

open(10,file=in1)
open(11,file=in2)
do i=1,N1
   read(10,*) coor1(1,i),coor1(2,i),temp1(i)
   do k=1,kmax
     if (nint(coor1(2,i)*1000) ==-nint(1000*zd(k))) ik1(k)=i
   enddo
enddo
do i=1,N2
   read(11,*) coor2(1,i),coor2(2,i),temp2(i)
   do k=1,kmax
     if (nint(coor2(2,i)*1000) ==-nint(1000*zd(k))) ik2(k)=i
   enddo
enddo
do k=1,7
   write(6,'(2i5,f12.1)') ik1(k),ik2(k),zd(k)
enddo
do k=1,7
   if (ik1(k)>0.and.ik2(k)>0) then
      write(6,*) coor1(2,ik1(k)),coor2(2,ik2(k)),temp1(ik1(k)),temp2(ik2(k))
   endif
enddo


end program table_it

