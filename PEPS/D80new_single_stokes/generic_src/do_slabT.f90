! output_choice: 2=just collect slab surface temperature 
!                1=output slab surface T and Qsh
subroutine do_slabT(output_choice,kmesh,kprob,isol,iuser_here,user_here,ioutputstep)
use control
use sepmodulecons
implicit none
integer :: output_choice,kmesh,kprob,isol,iuser_here(*)
real(kind=8) :: user_here(*)

integer, parameter :: NFUNC=10000
real(kind=8) :: funcx(2*NFUNC),funcy(2*NFUNC),funccf,x,y
real(kind=8) :: Qsh,fH2O,get_pressure,zmoho,pressure
integer :: icurvs(2),i,ioutputstep,overriding_type
logical :: first=.true.
character(len=120) :: fname
save first

write(6,*) 'do_slabT should not be called in this version',output_choice,ioutputstep
call instop

funcx(1)=NFUNC*1.0_8
funcy(1)=NFUNC*1.0_8
icurvs(1)=1
icurvs(2)=110
overriding_type = incons(15)
zmoho = rlcons(26)


if (shearstresstest) then
   open(9,file='sheartest.dat')
   x=0
   if (.not.allocated(slabT)) allocate(slabT(3,80))
   filled_slabT=.true.
   nslabT=80
   do i=1,80
      y=-i*1.0_8
      slabT(1,i)=0.0_8
      slabT(2,i)=y
      slabT(3,i)=-dTdztest*y ! linear gradient of 7 K/km     
   enddo
!  write(6,*) 'muprime: ',muprime_SZ
   do i=1,80
      y=slabT(2,i)
      Qsh=funccf(ishearchoice+11000,x,y,0.0_8)
      ! redimensionalize
      Qsh = Qsh*0.029/11.26d0
      pressure=-2800*9.8*y*1e3
      write(9,'(5e15.7)') slabT(2,i),slabT(3,i),Qsh,fH2O(pressure,slabT(3,i)),Qsh/slab_velocity_SI
   enddo
   close(9)
   deallocate(slabT)
!  write(6,*) 'muprime: ',muprime_SZ
   return
endif

call compcr(0,kmesh,kprob,isol,0,icurvs,funcx,funcy)
nslabT=nint(funcx(5)/2)
if (first) then
   allocate(slabT(3,nslabT))
   first=.false.
endif
if (output_choice==2) then
   ! just store slab T for use in building rhsd
   do i=1,nslabT
      slabT(1,i)=funcx(4+2*i)
      slabT(2,i)=funcx(5+2*i)
      slabT(3,i)=funcy(5+i)
      ! write(6,'(3e15.3)') slabT(:,i)
      if (-int(slabT(2,i)*1e3_8)==int(40e3)) Tslab_at40=funcy(5+i)
   enddo
   write(6,*) 'T40 = ',Tslab_at40
   filled_slabT=.true.
   skip_slabT=.false.
   ipslabT=0
else if (output_choice==1) then
   write(fname,'(''slab_xzTQ.'',i3.3)') ioutputstep
   open(9,file=fname)
   do i=1,nslabT
      x=funcx(4+2*i)
      y=funcx(5+2*i)
      skip_slabT=.false.
      ! signal by adding 1000 that we are not going to skip nodes
      Qsh=funccf(ishearchoice+1000,x,y,0.0_8)
      ! redimensionalize
      Qsh = Qsh*0.029/11.26d0
      write(9,'(5e15.7)') x,-y,funcy(5+i),Qsh,slabT(3,i)
   enddo
   close(9)
else
   write(6,*) 'PERROR(do_slabT): incorrect choice parameter ',output_choice
   call instop
endif

end subroutine do_slabT
