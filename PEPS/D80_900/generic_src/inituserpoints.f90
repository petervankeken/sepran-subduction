subroutine inituserpoints
use control
use sepmodulemain
use sepmodulekmesh
implicit none
interface
  subroutine assignuserpoint(userp,kmeshl,coor,nuspnt)
    integer,intent(in) :: nuspnt,kmeshl(:)
    real(kind=8), intent(in) :: coor(:,:)
    real(kind=8), intent(out) :: userp(:)
  end subroutine assignuserpoint
end interface

if (nuspnt.gt.NUSERMAX) then
   write(6,*) 'inituserpoint: nuspnt > NUSERMAX'
   stop
endif

call assignuserpoint(userp,kmeshl,coor,nuspnt)
 

end subroutine inituserpoints

subroutine assignuserpoint(userp,kmeshl,coor,nuspnt) 
implicit none
integer,intent(in) :: nuspnt,kmeshl(:)
real(kind=8), intent(in) :: coor(:,:)
real(kind=8), intent(out) :: userp(:)
integer :: i,nod

do i=1,nuspnt
   nod = kmeshl(i)
   write(6,*) i,nod
   if (nod>0) then
      userp(2*i-1) = coor(1,nod)
      userp(2*i) = coor(2,nod)
   else
      ! userpoint is not defined
      userp(2*i-1) = -99
      userp(2*i) = -99
   endif
enddo

return
end subroutine assignuserpoint

