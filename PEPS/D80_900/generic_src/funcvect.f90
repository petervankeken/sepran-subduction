! *************************************************************
! *   FUNCVECT
! *   User defined function used in creation of vectors
! *   Called when OLD_VECT=ichoice is specified in CREATE block
! *
! *   Parameters
! *      ICHOICE   i    choice parameter (see below)
! *      NDIM      i    dimension of space
! *      COOR      i    Array containing coordinates of nodal points
! *      NUMNODES  i    Total number of nodal points
! *      UOLD      i    Array containing 'old' vectors
! *      NUOLD     i    Number of old vectors
! *      RESULT    o    Array into which the resulting function is to be stored
! *      NPHYS     i    Maximum number of degrees of freedom in old vectors
! *  
! *   ICHOICE=1:
! *      Compute viscosity from strain rate and temperature
! *      through FNV003; store log(viscosity) and log(secsqrt)
! *      Specify in the CREATE block:
! *        old_vector=1,seq_vector=V$temp,V$secsqrt,surfaces(s6)
! *
! *   PvK 111400
! *************************************************************
subroutine funcvect(ichoice,ndim,coor,numnodes,uold,nuold,result,nphys)
implicit none 
integer :: i,ichoice,ndim,numnodes,nuold,nphys
real(kind=8) :: coor(ndim,numnodes),uold(numnodes,nphys,nuold)
real(kind=8) :: result(numnodes,*)
real(kind=8) :: temp(2),secsqrt,secinv,x,y,z,u,v,w,fnv003

if (ichoice==1) then
   if (nphys /= 1) then
      write(6,*) 'PERROR(funcvect): nphys should be 1'
      write(6,*) ' for viscosity vector'
      call instop
   endif
   ! compute viscosity
   do i=1,numnodes
      temp(2) = uold(i,1,1)
      secsqrt = uold(i,1,2)
      secinv = secsqrt*secsqrt
      x = coor(1,i)
      y = coor(2,i)
      z = 0.
      u = 0.
      v = 0.
      w = 0.
      result(i,1) = fnv003(x,y,z,u,v,w,secinv,1,1,temp)
   enddo

else if (ichoice==2) then

   ! extract pressure

   do i=1,numnodes
      result(i,1) = uold(i,3,1)
      ! result(i,1) = coor(2,i) + 2*coor(1,i)
   enddo
   ! write(6,*) 'numnodes: ',numnodes,nuold,nphys
   ! do i=1,numnodes,100
   !    write(6,'(''uvp: '',5e15.7)') coor(1,i),coor(2,i),uold(i,1,1),uold(i,2,1),uold(i,3,1)
   ! enddo 

endif

return
end subroutine funcvect

