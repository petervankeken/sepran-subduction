subroutine sepgetprobinfo(nphys_here,nunkp_here,nusol_here,isol_here)
use sepmodulemain
use sepmodulekprob
implicit none
integer :: nphys_here, nunkp_here, isol_here, nusol_here

call sepactsolbf1(isol_here)
nphys_here = nphysi
nunkp_here = nunkpi
nusol_here = nusoli
end subroutine sepgetprobinfo

subroutine sepgetmeshinfo(ndim_here,npoint_here,npelm_here,nelgrp_here,nelem_here)
use sepmodulemain
use sepmodulekmesh
use sepmodulecpack
implicit none
integer :: ndim_here, npoint_here,npelm_here,nelgrp_here,nelem_here

!write(6,*) 'ndim = ',ndim,npoint,inodenr
ndim_here = ndim
npoint_here= npoint
npelm_here=nelgrp
nelem_here=nelem
end subroutine sepgetmeshinfo


subroutine sepgetrhsdinfo(irhsd)
use sepmodulevecs
implicit none
integer :: irhsd
write(6,*) 'rhsd complexity: ',ks(irhsd)%compl

end subroutine sepgetrhsdinfo

