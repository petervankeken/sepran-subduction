module qsortc_module
  implicit none
  public :: QsortC
  private :: Partition
contains
  recursive subroutine QsortC(A)
    real,intent(inout),dimension(:) :: A
    integer :: iq
    if (size(A)>1) then
       call Partition(A, iq)
       call QsortC(A(:iq-1))
       call QsortC(A(iq:))
    endif
  end subroutine QsortC

  subroutine Partition(A, marker)
    real, intent(inout), dimension(:) :: A
    integer, intent(out) :: marker
    integer :: i,j
    real :: temp
    real :: x
    x=A(1)
    i=0
    j=size(A)+1
    do
       j=j-1
       do 
          if (A(j) <= x) exit
          j=j-1
       enddo
       i=i+1
       do
          if (A(i) >= x) exit
          i=i+1
       enddo
       if (i<j) then
          temp=A(i)
          A(i)=A(j)
          A(j)=temp
       else if (i==j) then
          marker=i+1
          return
       else
          marker=i
          return
       endif
   enddo
 end subroutine Partition
end module qsortc_module

program minmaxavreg
use qsortc_module
implicit none

integer,parameter :: NSZ=56,NP=31
integer :: isz,ip
real :: dP=0.1,Plevel=0.5
real :: T(NSZ,NP),median
character(len=180) :: fname,systemcall

do isz=1,NSZ !NZ
  write(systemcall,'(''cp '',i2.2,''_*/TP.reg ./TP.reg'')') isz
  ! write(6,*) systemcall
  call system(systemcall)
  open(9,file='TP.reg')
  do ip=1,31
     read(9,*) T(isz,ip)
  enddo
  close(9)
enddo
do ip=1,NP
   Plevel=0.5+(ip-1)*dp
   call QsortC(T(1:NSZ,ip))
   !write(6,'(56i5)') nint(T(1:NSZ,ip))
   median=T(NSZ/2,ip)+T(NSZ/2,ip)+1
   median=0.5*median
   write(6,'(5f12.1)') Plevel,minval(T(1:NSZ,ip)),sum(T(1:NSZ,ip))/NSZ,maxval(T(1:NSZ,ip)),median
enddo

open(9,file='envelope.dat')
do ip=1,NP 
   Plevel=0.5+(ip-1)*dp
   write(9,*) minval(T(1:NSZ,ip)),Plevel
enddo
do ip=NP,1,-1
   Plevel=0.5+(ip-1)*dp
   write(9,*) maxval(T(1:NSZ,ip)),Plevel
enddo
close(9)


!write(6,*) 'minimum : ',minval(T(1:NSZ,1))
!write(6,*) 'maximum : ',maxval(T(1:NSZ,1))
!write(6,*) 'average : ',sum(T(1:NSZ,1))/NSZ



end program minmaxavreg
