! *************************************************************
! *   USERBOOL
! *   Function used to test whether main steady state iteration
! *   has converged. Also provides output on # of iterations,
! *************************************************************
logical function userbool(k)
use sepmoduletime
use sepmodulecons
implicit none
integer k

real(kind=8) :: difference,eps_loop,dif1,dif2,gnus,vrms,eps_subloop
integer :: iteration,maxiter,iter_sub,max_subiter,itypv
integer :: steady_state
real(kind=8) :: tnow,t_end
logical :: first,first5
save iteration,iter_sub,first,first5
data iteration,iter_sub,first,first5/0,0,.true.,.true./

itypv=nint(scalars(12))
steady_state = incons(13)

if (k==1) then
   ! Main loop for steady state
   if (steady_state==0) then
      ! time-dependent case; skip this loop
        userbool=.false.
        return
   endif
   iter_sub=0
   eps_loop=rlcons(6)
   maxiter=incons(9)
   dif1=1
   dif2=1
   write(6,*) 'scalars: ',scalars(1:4)
!  if (scalars(3)>0) dif1 = scalars(1)/scalars(3)
   if (scalars(4)>0) dif2 = scalars(2)/scalars(4)
   write(6,*) 'scalar2, scalar4: ',scalars(2),scalars(4)
   write(6,*)
   write(6,'(''ITERATION: max_dif,itypv,eps_loop '',2i5,2e10.3)')iteration,nint(scalars(12)),dif2,eps_loop
   write(6,*)
   iteration=iteration+1

   ! force at least one iteration
   if (dif2>eps_loop.or.iteration==1) then
      userbool=.true.
   else
      userbool=.false.
   endif

   if (iteration>maxiter) then
      userbool=.false.
   endif

else if (k==2) then

   ! sub loop for velocity
   eps_subloop=rlcons(9)
   max_subiter = incons(12)
   dif1=1d0
   if (scalars(3).gt.0) dif1 = scalars(1)/scalars(3)
   iter_sub=iter_sub+1
   write(6,*)  'SUB_ITERATION : ',iter_sub,dif1

   if (dif1>eps_subloop) then
      userbool=.true.
   else
      userbool=.false.
   endif
   if (iter_sub>max_subiter) then
      userbool=.false.
   endif

else if (k.eq.3) then

   ! time-dependent case
   ! first check to see whether we really are in time-dependent mode
   steady_state = incons(13)
   if (steady_state==1) then
      write(6,*) '**************************'
      write(6,*) '* STEADY STATE ITERATION *'
      write(6,*) '**************************'
      userbool = .false.
      return
   else
      if (first) then
         write(6,*) '******************************'
         write(6,*) '* TIME DEPENDENT INTEGRATION *'
         write(6,*) '******************************'
         first=.false.
      endif
      t_end = scalars(8)
      tnow = scalars(5)
      if (t<t_end.and.tnow<t_end) then
         userbool = .true.
      else
         userbool = .false.
      endif
   endif

else if (k==4) then
   if (nint(scalars(12))==0) then ! isoviscous
      userbool=.false.
   endif
   ! non-linear heat equation only
   eps_loop=rlcons(6)
   maxiter=incons(9)
   dif1=1
   dif2=1
   write(6,*) 'scalars: ',scalars(1:4)
!  if (scalars(3)>0) dif1 = scalars(1)/scalars(3)
   if (scalars(4)>0) dif2 = scalars(2)/scalars(4)

   write(6,*)
   write(6,'(''SUB_ITERATION: max_dif,itypv,eps_loop '',2i5,2e10.3)')iter_sub,nint(scalars(12)),dif2,eps_loop
   write(6,*)
   iter_sub=iter_sub+1

   ! force at least one iteration
   if (dif2>eps_loop.or.iter_sub==1) then
      userbool=.true.
   else
      userbool=.false.
   endif

   if (iteration>maxiter) then
      userbool=.false.
   endif

else if (k==5) then

   if (steady_state==0) then
      ! ignore with time-dependence
      userbool=.false.
      return
   endif

   ! used only once in steady state loop
   if (first5) then
      write(6,*) 'STEADY STATE ITERATION: GENERATE T_iso'
      userbool = .true.
      first5 = .false.
   else
      userbool = .false.
   endif

endif

end function userbool


