subroutine fine_out(isol,bounds)
use sepmodulemain
implicit none
integer,intent(in) :: isol
real(kind=8) :: bounds(2,2)
real(kind=8),allocatable :: coor(:,:),usol(:)
real(kind=8) :: dx,dy,x,y
integer :: nx,ny,ntot,i,j,ip
integer :: iinmap_here(5),map_here(5)

iinmap_here(1)=2
iinmap_here(2)=1
dx=bounds(1,2)-bounds(1,1)
dy=bounds(2,2)-bounds(2,1)
write(6,*) 'fine_out: ',dx,dy
nx=dx+1
ny=dy+1
ntot=nx*ny
allocate(coor(2,ntot),usol(ntot))

ip=0
do j=1,ny
   y=bounds(2,1)+(j-1)
   do i=1,nx
      x=bounds(1,1)+(i-1)
      ip=ip+1
      coor(1,ip)=x
      coor(2,ip)=y
   enddo
enddo
call intcoor(kmesh,kprob,isol,usol,coor,1,ntot,2,iinmap_here,map_here)
open(9,file='fine.out')
do ip=1,ntot
   write(9,'(3f15.2)') coor(1,ip),coor(2,ip),usol(ip)
enddo
close(9)

deallocate(coor,usol)
end subroutine fine_out

