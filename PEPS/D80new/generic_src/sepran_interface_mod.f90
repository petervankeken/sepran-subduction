module sepran_interface
implicit none
interface
   subroutine sol2vtu(ichoice,isol,basename,idegfd,namedof)
      integer,intent(in) :: ichoice ! 1=single scalar; 2=(u,v,p) and output (u,v) as vector, p as scalar
      integer,intent(in) :: isol  ! standard sepran array
      character(len=*),intent(in) :: basename,namedof(:)
   end subroutine sol2vtu
 
   subroutine pefilbuoy(ic,fbuoy,isol)
     integer,intent(in) :: ic,isol
     real(kind=8),intent(inout) :: fbuoy(:)
   end subroutine pefilbuoy

   subroutine sepgetprobinfo(nphys_here,nunkp_here,nusol_here,isol_here)
     integer :: nphys_here, nunkp_here, isol_here, nusol_here
   end subroutine sepgetprobinfo

   subroutine sepgetmeshinfo(ndim_here,npoint_here,npelm_here,nelgrp_here,nelem_here)
     integer :: ndim_here,npoint_here,npelm_here,nelgrp_here,nelem_here
   end subroutine sepgetmeshinfo

   subroutine sepgetrhsdinfo(irhsd)
     integer :: irhsd
   end subroutine sepgetrhsdinfo

   subroutine pvk_allocate(array,length_array,name_array)
     real(kind=8),allocatable :: array(:)
     integer,intent(in) :: length_array
     character(len=*),intent(in) :: name_array
   end subroutine pvk_allocate

  subroutine pecopy(ichoice,user,isol)
     integer,intent(in) :: ichoice,isol
     real(kind=8),intent(inout) :: user(:)
  end subroutine pecopy

end interface
end module sepran_interface
