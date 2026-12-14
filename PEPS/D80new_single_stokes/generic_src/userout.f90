! *************************************************************
! *   USEROUT
! *
! *   Code to output surface heat flow and geotherm along
! *   slab interface
! *   Dimensional heat flow by q=q'/r, with r=1d0/(k*dT/dz)=
! *    1d0/(2.5*1/1e3)=400; or q=q'/0.4 to output in mW/m^2.
! *************************************************************
subroutine userout(isol,isequence)
use sepmodulemain
use sepmodulecons
use sepran_interface
use control
implicit none
integer :: isol(*),isequence
integer :: npoint,icurvs(10),npcurv
integer,parameter ::  NPMAX=215*500,NCMAX=20000
real(kind=8) :: funcx(NCMAX),funcy(NCMAX),coor(2,NPMAX),funcy2(NCMAX),funcy3(NCMAX),funcy4(NCMAX),funcy5(NCMAX)
real(kind=8) :: solint(NPMAX),d,x0,x1,x2,y0,y1,y2,xs(NCMAX),ys(NCMAX)
real(kind=8) :: top_oc(2,NCMAX),ss(NCMAX),xs0,ys0
real(kind=8) :: p,x,y,z,adiabat,depth,ydim,get_pressure
real(kind=8) :: dx,dy,ylmax,xlmax,ds,sstart,stot,speed
integer :: iinmap0(10),map0(5),iinmap2(10),map2(5),i,j,iinmap3(10),map3(5)
integer :: ip,ncoor,ic,ip1,ix,iy,itypv,np
integer,parameter :: icmin=-10,icmax=20
integer :: np_slab(icmin:icmax),ip_slab(icmin:icmax),nslabpath
integer :: npa_slab(icmin:icmax),ipa_slab(icmin:icmax)
real(kind=8) :: xcc,ycc,ucc,uc,vcc,vc,vels
real(kind=8) :: resolution_min,velocity_max,dtmain,time_scale
real(kind=8) :: velocity_max_dim,depthmax
real(kind=8) :: tnow,tnext,tnextoutput,toutputstep,do_output
real(kind=8) :: cfl_fac,u,v,func,funcbc,velocity_scale,Dsed_here
real(kind=8) :: half, Dsed_at_trench,Dsed_at_wedge,y_erosion_complete
real(kind=8) :: zmid,f,depth_initial,depth_here,final_depth,trench_depth
real(kind=8) :: dcross,cross_diff,dist_from_last_cross
real(kind=8) :: computed_depth(icmin:icmax)
real(kind=8),dimension(:),allocatable :: stresstensor,angle
integer :: idegfd
character(len=120) ::namedof(4)
integer :: ioutputstep,steady_state
logical :: slabfirst
integer :: islabstart,ips
integer :: overriding_type
real(kind=8) :: coorone(2*10000),Tone(10000),zmoho
character(len=120) :: fname,rname
real(kind=8) :: bounds(2,2),user_here(100),stress_n,stress_t,stress
integer :: SZ_number,nSZchar,iuser_here(100),ichoice
logical :: first,first_ichoice1=.true.
character(len=80) :: SZ_name
save iinmap0,iinmap2,first_ichoice1,iinmap3
save map0,map2,map3
save first,SZ_number,SZ_name,nSZchar
data first /.true./

!write(6,*) 'in userout'
if (isequence==911) then
   write(6,*) 'useroutput calls 911'
   call instop
endif
iuser_here=0
iuser_here(1)=100
user_here=0.0_8
user_here(1)=100.0_8
ioutputstep = nint(scalars(15))
steady_state = incons(13)
overriding_type = incons(15)
zmoho = rlcons(26)
trench_depth = -userp(2)
itypv=nint(scalars(12))

Dsed_at_trench = rlcons(32)
Dsed_at_wedge = rlcons(33)
y_erosion_complete = rlcons(34)
funcx(1)=NCMAX
funcy(1)=NCMAX
funcy2(1)=NCMAX
funcy3(1)=NCMAX
funcy4(1)=NCMAX
funcy5(1)=NCMAX

if (first) then
   open(99,file='cornerflow.log')
endif
open(98,file='../SZ.name')
read(98,'(a)') SZ_name
read(SZ_name,'(i2)') SZ_number
close(98)
open(98,file='../SZ.sedthickness')
write(98,*) Dsed_at_wedge
close(98)
nSZchar = len_trim(SZ_name)

if (isequence == 12) then
!  write(6,*) 'isequence=12'
   ! compute shear stress along the plate interface
   icurvs(1)=1
   icurvs(2)=102
! this does not seem to work, presumably because compcr wants 
! a vector with 3 dofs (sigma_xx,sigma_yy,sigma_xy) and 
! deriv computes on with 6 dofs (sigma_xx,sigma_yy,sigma_zz,sigma_xy,...).
! n \cdot sigma \cdot t
!  call compcr(0,kmesh,kprob,isol(9),-4,icurvs,funcx,funcy)
! n \cdot sigma \cdot n
!  call compcr(0,kmesh,kprob,isol(9),-3,icurvs,funcx,funcy2)

   ! so instead, construct sigma_n and sigma_t ourselves
   call compcr(-1,kmesh,kprob,isol(9),0,icurvs,funcx,funcy)
   np=nint(funcx(5)/2)
   do i=1,np
      write(6,*) 'funcx: ',i,funcx(4+2*i),funcx(5+2*i)
   enddo
   if (.not.allocated(stresstensor)) then
      allocate(stresstensor(5*np)) ! sxx,syy,sxy,st,sn
      allocate(angle(np))
   endif
   ! sxx
   call compcr(0,kmesh,kprob,isol(9),1,icurvs,funcx,funcy)
   stresstensor(1:np)=funcy(6:5+np)
   ! syy
   call compcr(0,kmesh,kprob,isol(9),2,icurvs,funcx,funcy)
   stresstensor(np+1:2*np)=funcy(6:5+np)
   ! sxy
   call compcr(0,kmesh,kprob,isol(9),4,icurvs,funcx,funcy)
   stresstensor(2*np+1:3*np)=funcy(6:5+np)
   call findstressprojection(np,funcx(6),stresstensor,angle)

   ! second invariant of strain rate tensor
   call compcr(0,kmesh,kprob,isol(7),0,icurvs,funcx,funcy)
   write(6,*) 'edot: ',minval(funcy(6:5+np)),maxval(funcy(6:5+np))
   ! viscosity
   call compcr(0,kmesh,kprob,isol(8),0,icurvs,funcx,funcy2)
   call compcr(0,kmesh,kprob,isol(1),0,icurvs,funcx,funcy3)
   call compcr(0,kmesh,kprob,isol(2),0,icurvs,funcx,funcy4)
   write(fname,'(''slabshearstress.'',i3.3)') ioutputstep
   open(9,file=fname)
   write(9,'(12a15)') 'x','y','sxx, MPa','syy, MPa','sxy, MPa','st, MPa','sn, MPa','stress, MPa', & 
      & 'edot, 1e-15/s','eta, 1e21 Pas','stress from edot*eta','angle'
   do i=2,np-1 ! exclude endpoints
      stress_t=stresstensor(3*np+i)
      stress_n=stresstensor(4*np+i)
      stress=sqrt(stress_n*stress_n+stress_t*stress_t)
      write(9,'(12e15.7)') funcx(4+2*i),funcx(5+2*i),727.7*stresstensor(i:4*np+i:np), &
          & 727.7*stress,727.7*funcy(5+i),funcy2(5+i),727.7*funcy(5+i)*funcy2(5+i),angle(i)
      write(6,'(''z,edot,u,v: '',5f12.3)') funcx(5+2*i),funcy(5+i),funcy3(4+2*i),funcy3(5+2*i),funcy4(5+i)
   enddo
   close(9)
   if (allocated(stresstensor)) deallocate(stresstensor)
   if (allocated(angle)) deallocate(angle)

else if (isequence == 11) then
!  write(6,*) 'isequence=11'

   ! detailed output near coupling point
   ! velocity, velocity gradients, pressure, etc. in elements
   open(9,file='../bounds.in') 
   read(9,*) bounds(1,1),bounds(1,2)
   read(9,*) bounds(2,1),bounds(2,2)
   close(9)
   ! only for npelm=6
   ! call couplingout(kmesh,kprob,isol(1),bounds)
   ! and fine output on regular grid of temperature
   call fine_out(isol(2),bounds)

else if (isequence.eq.1) then
!  write(6,*) 'isequence=1'

   if (steady_state.eq.1) then
      if (first) then
         ioutputstep=0
         call system("mkdir -p data")
      else
         ioutputstep=1
      endif
   else
      call system("rm -f sepcomp.out")
      if (first) then
         iinmap0=0
         iinmap2=0
         iinmap3=0
         iinmap0(1)=2
         iinmap2(1)=2
         iinmap3(1)=2
!        iinmap0(2)=1
!        iinmap2(2)=1
!        iinmap3(2)=1
         tnow = scalars(5)
         call system("mkdir -p data")
         write(99,*) 'start at time tnow = ',tnow
      else
         dtmain = scalars(6)
         tnow = scalars(5)
         tnow = tnow + dtmain
         write(99,*) 'tnow has become ',tnow,dtmain
         scalars(5) = tnow
         do_output = scalars(14)
         if (do_output==0) then
            return
         else
            do_output = 0
            scalars(14) = do_output
         endif
     endif
  endif

  write(99,*) 'output sn=1 steady_state=',steady_state,ioutputstep

!  ! output T and Qsh along slab surface
!  call do_slabT(1,kmesh,kprob,isol(2),iuser_here,user_here,nint(scalars(15)))
!  if (first_ichoice1.and.itypv==0) then
!     call system("cp slab_xzTQ.000 slab_xzTQ.isolin")
!     first_ichoice1=.false.
!  else if (itypv==0) then
!     call system("cp slab_xzTQ.000 slab_xzTQ.isononlin")
!  endif

  ichoice=1
  namedof(1)='temperature'
  idegfd=0
  write(fname,'(''T_'',i3.3)') ioutputstep
! needs fixing for element 802
  call sol2vtu(ichoice,isol(2),fname,idegfd,namedof)
  ichoice=2
  namedof(1)='UVP'
  idegfd=0
! something goes wrong for 900
! write(fname,'(''UV_'',i3.3)') ioutputstep
! needs fixing for element 802
! call sol2vtu(ichoice,isol(1),fname,idegfd,namedof)

  ! extract heat flow along surface from dT/dx 
  ! compute (grad T, n) where n is the normal to curve 100
  icurvs(1)=0
  icurvs(2)=200
  ! when computing just vertical with number=2  make sure 
  ! to output negative funcx(5+2*i)...
  ! write(6,*) 'heatflow'
  call compcr(0,kmesh,kprob,isol(6),-1,icurvs,funcx,funcy)
  npcurv = funcx(5)/2
  ! do i=1,npcurv
  !    write(6,'(''dTdx: '',3f8.3)') funcx(5+2*i-1),funcx(5+2*i),funcy(5+i)
  ! enddo

  ! Output non-dimensional data
  write(fname,'(''dtdx.'',i3.3)') ioutputstep
  open(9,file=fname)
  rewind(9)
  do i=1,npcurv
     write(9,*) funcx(5+2*i-1),funcy(5+i),funcy(5+i)/0.4
  enddo
  close(9)

  ! Extract temperature along top of slab; output in (z,T) and (p,T)
  icurvs(1)=0
  icurvs(2)=210
  ! write(6,*) 'temp along slab surface'
  call compcr(0,kmesh,kprob,isol(2),0,icurvs,funcx,funcy)
  npcurv = funcx(5)/2
  ! write(6,*) 
  ! do i=1,npcurv
  !   write(6,'(''T: '',3f8.3)') funcx(5+2*i-1),funcx(5+2*i),funcy(5+i)
  ! enddo

  ! output in (z,T) where T is in C and z is in km.
  write(fname,'(''slabT_z'',i3.3,''.dat'')') ioutputstep
  open(9,file=fname)
  rewind(9)
  do i=1,npcurv
     x=funcx(4+2*i)
     y=funcx(5+2*i)
     write(9,'(3f20.7)') funcy(5+i)+adiabat(x,-y),-y,funcy(5+i)
  enddo
  close(9)
  write(fname,'(''slabT_p'',i3.3,''.dat'')') ioutputstep
  open(9,file=fname)
  rewind(9)
  depth=userp(2)
  do i=1,npcurv
     x = funcx(5+2*i-1)
     y = funcx(5+2*i)
     write(9,'(3f20.7)') funcy(5+i)+adiabat(x,-y),get_pressure(x,-y,overriding_type,zmoho)
  enddo
  close(9)
  ! *** Extract temperature along Moho ; output in (x,T)
  icurvs(1)=0
  icurvs(2)=207
  ! write(6,*) 'temp along Moho'
  call compcr(0,kmesh,kprob,isol(2),0,icurvs,funcx,funcy)
  npcurv = funcx(5)/2
  write(fname,'(''MohoT.'',i3.3)') ioutputstep
  open(9,file=fname)
  do i=1,npcurv
     write(9,*) funcx(4+2*i),funcy(5+i)
  enddo
  close(9)
  ! output T at trench side
  icurvs(1)=0
  icurvs(2)=203
  ! write(6,*) 'temp trench side '
  call compcr(0,kmesh,kprob,isol(2),0,icurvs,funcx,funcy)
  npcurv = funcx(5)/2
  write(fname,'(''T_trench.'',i3.3)') ioutputstep
  open(9,file=fname)
  do i=1,npcurv
     x = funcx(5+2*i-1)
     y = funcx(5+2*i)
     ydim = depth-y
     write(9,'(3f20.7)') y,funcy(5+i),funcy(5+i)+adiabat(x,-y)
  enddo
  close(9)

  ! output T at backarc
  depth = userp(8)
  icurvs(1)=0
  icurvs(2)=209
  ! write(6,*) 'temp back arc'
  call compcr(0,kmesh,kprob,isol(2),0,icurvs,funcx,funcy)
  npcurv = funcx(5)/2
  write(fname,'(''T_backarc.'',i3.3)') ioutputstep
  open(9,file=fname)
  do i=1,npcurv
     x = funcx(5+2*i-1)
     y = funcx(5+2*i)
     ydim = depth-y
     write(9,'(3f20.7)') y,funcy(5+i),funcy(5+i)+adiabat(x,-y)
  enddo
  close(9)

  ! output UV along slab surface
  icurvs(1)=0
  icurvs(2)=210
  call compcr(0,kmesh,kprob,isol(1),1,icurvs,funcx,funcy)
  call compcr(0,kmesh,kprob,isol(1),2,icurvs,funcx,funcy2)
  call compcr(0,kmesh,kprob,isol(2),1,icurvs,funcx,funcy3)
  npcurv = funcx(5)/2
  write(fname,'(''UVT_slab_compcr.'',i3.3)') ioutputstep
  open(9,file=fname)
  do i=1,npcurv
     x = funcx(4+2*i)
     y = funcx(5+2*i)
     write(9,'(5f15.7)') x,y,funcy(5+i),funcy2(5+i),funcy3(5+i)
  enddo
  close(9)
  write(fname,'(''T_slab_compcr.'',i3.3)') ioutputstep
  open(9,file=fname)
  do i=1,npcurv
     x = funcx(4+2*i)
     y = funcx(5+2*i)
     write(9,'(3f15.7)') x,y,funcy3(5+i)
  enddo
  close(9)

  ! output UV at base of the wedge
  icurvs(1)=0
  icurvs(2)=109
  call compcr(0,kmesh,kprob,isol(1),1,icurvs,funcx,funcy)
  npcurv = funcx(5)/2
  write(fname,'(''U_base_of_wedge.'',i3.3)') ioutputstep
  open(9,file=fname)
  do i=1,npcurv
     x = funcx(4+2*i)
     y = funcx(5+2*i)
     write(9,*) x,y,funcy(5+i)
  enddo
  close(9)
  call compcr(0,kmesh,kprob,isol(1),2,icurvs,funcx,funcy)
  npcurv = funcx(5)/2
  write(fname,'(''V_base_of_wedge.'',i3.3)') ioutputstep
  open(9,file=fname)
  do i=1,npcurv
     x = funcx(4+2*i)
     y = funcx(5+2*i)
     write(9,*) x,y,funcy(5+i)
  enddo

  ! *** output UV at the wedge inflow/outflow
  icurvs(1)=0
  icurvs(2)=208
  call compcr(0,kmesh,kprob,isol(1),1,icurvs,funcx,funcy)
  npcurv = funcx(5)/2
  write(fname,'(''U_wedge.'',i3.3)') ioutputstep
  open(9,file=fname)
  do i=1,npcurv
     x = funcx(4+2*i)
     y = funcx(5+2*i)
     write(9,*) x,y,funcy(5+i)
  enddo
  close(9)
  call compcr(0,kmesh,kprob,isol(1),2,icurvs,funcx,funcy)
  npcurv = funcx(5)/2
  write(fname,'(''V_wedge.'',i3.3)') ioutputstep
  open(9,file=fname)
  do i=1,npcurv
     x = funcx(4+2*i)
     y = funcx(5+2*i)
     write(9,*) x,y,funcy(6+i)
  enddo
  close(9)

  ! Extract temperature in crust of subducting slab. 
  ! First build a grid of coordinates that runs parallel to the top of the slab.
  ! Get coordinates of the top of the slab (curve 110)
  icurvs(1)=0
  icurvs(2)=210
  call compcr(0,kmesh,kprob,isol(2),0,icurvs,funcx,funcy)
  npcurv = funcx(5)/2
  ! get rid of duplicate points
  xs(1) = funcx(6)
  ys(1) = funcx(7)
  ip=1
  do i=2,npcurv
     x0 = funcx(5+2*i-1)
     y0 = funcx(5+2*i)
     if (x0>xs(ip)) then
        ip=ip+1
        xs(ip) = x0
        ys(ip) = y0
     endif
  enddo
  npcurv = ip
  if (npcurv.gt.NCMAX) then
     write(6,*) 'PERROR(userout): ncoor > NCMAX'
     write(6,*) 'ncoor: ',ncoor
     write(6,*) 'NCMAX: ',NCMAX
     call instop
  endif
  open(9,file='top_of_sediments.dat') 
  xs0=xs(1)
  ys0=ys(1)
  do i=1,npcurv
     ss(i)=sqrt( (xs(i)-xs0)*(xs(i)-xs0)+(ys(i)-ys0)*(ys(i)-ys0) )
     write(9,'(3f10.3)') xs(i),ys(i),ss(i)
  enddo
  close(9)

  ! Create a couple of files to allow for sanity checks
  ! output velocity from func along top of slab
  open(9,file='uv_func_slab.dat')
  do i=1,npcurv
     u = func(10,xs(i),ys(i),xs(i))
     v = func(11,xs(i),ys(i),xs(i))
     write(9,'(5f17.7)') xs(i),ys(i),u,v,sqrt(u*u+v*v)
  enddo
  close(9)
  ! *** output velocity from funcbc along top of slab
  open(9,file='uv_funcbc_slab.dat')
  do i=1,npcurv
       u = funcbc(10,xs(i),ys(i),xs(i))
       v = funcbc(11,xs(i),ys(i),xs(i))
       write(9,'(5f17.7)') xs(i),ys(i),u,v,sqrt(u*u+v*v)
  enddo
  close(9)

  ! Get information in particle paths that run parallel
  ! to the top of the slab or top of the crust
  ! Start at 15 km depth and continue through a depth defined
  ! as 240 km if depth of SZ is deeper than 250; or depth of SZ minus 10 km
  ! if it is less deep
  ! 
  !                                                        (j=-4; 96) 1.5 km above top of slab + sediments
  !                                                        (j=-3; 97) 0.5 km above top of slab + sediments
  !  ----------------------------------------------------  (j=-2; 98) curve 110 = top of slab + sediments 
  !                                                        (j=-1; 99) path in middle of sediment section
  !                            --------------------------  (j=0; 100) : top of oceanic crust 
  !       ---------------------                            (j=1; 101) : 0.15 km below top of oceanic crust (UV: 34)
  !  -----                                                 (j=2; 102) : 0.45 km below top of oceanic crust (LV: 33)
  !                                                        (j=3; 103) : 1.4 km below top of oceanic crust (dikes: 32)
  !                                                        (j=4; 104) : 2.5 km below top of oceanic crust (gabbro: 31)
  !                                                        (j=5; 105) : 3.5 km below top of oceanic crust (gabbro: 31)
  !                                                        (j=6; 106) : 4.5 km below top of oceanic crust (gabbro: 31)
  !                                                        (j=7; 107) : 5.5 km below top of oceanic crust (gabbro: 31)
  !                                                        (j=8; 108) : 6.5 km below top of oceanic crust (gabbro: 31)
  !                                                        (j=9; 109) : 7.5 km below top of oceanic crust (harzburgite)
  !                                                        (j=10; 110) : 8.5 km below top of oceanic crust (harzburgite)
  ! *************************************************************

  ! first count the number of points between 15 and 240 km depth
  depthmax = max(-240d0,ys(npcurv)+10)
  ! write(6,*) 'continue slabpaths to a depth of ',depthmax
  nslabpath=0
  slabfirst=.true.
  do i=1,npcurv
     if (ys(i).le.-10d0.and.ys(i).ge.depthmax) then
        if (slabfirst) then
           islabstart = i
           slabfirst=.false.
        endif
        nslabpath=nslabpath+1
     endif
  enddo
  ip=1
  do j=icmin,icmax
     ! identifiers for slab paths for output
     np_slab(j)=nslabpath
     npa_slab(j)=npcurv
     ipa_slab(j)=ip
     ip_slab(j)=ip+islabstart
     ip=ip+npcurv
  enddo
  ncoor = ip-1
  if (ncoor>NPMAX) then
     write(6,*) 'PERROR(userout): ncoor > NPMAX'
     write(6,*) 'ncoor, NPMAX = ',ncoor,NPMAX
     call instop
  endif

  xmin=xgridmin
  xmax=xgridmax
  ymin=depthmax
  ! ymax=min(-trench_depth,ygridmax)
  ! start at 15 km depth to avoid issues with facies computation
  ymax=min(-10d0,ygridmax)
  x0 = xs(1)
  y0 = ys(1)
 
! write(6,*) xmin,xmax,ymin,ymax
! call instop

  sstart = ss(islabstart)
  stot = sstart
  ! write(6,*) 'start of s: ',stot,stot/islabstart,islabstart
 
  ! 061009: Define top of slab as the top of the sediments, rather than as the 
  ! top of the oceanic crust. Keep curve j=0 as top of oceanic crust, but this 
  ! curve has now a variable depth below the top of the slab 
  ! which is represented by curve 110. j=-2 represents the top of the sediments.
  do j=icmin,icmax
     ! Loop over points in slab surface below 15 km depth
     ! For each point:
     !    Find coordinates and layer number on points above and below slab surface for slabpaths
     !    Do interpolation of T for slabpaths
     !    Output interpolated values
     
     !      i - counter for points along slab surface
     !      j - counter for slab paths
     !      ip - counter for points in each slab path
     dist_from_last_cross=0
     ip=0
     do i=1,npcurv
        ip=ip+1
        ! find line segment and determine normal into the slab from it
        ! x0,y0 and x1,y1 are always at the top of the sediments, and separated by a distance d
        x0 = xs(i)
        y0 = ys(i)
        x1 = xs(i+1)
        y1 = ys(i+1)
        d = sqrt((x1-x0)*(x1-x0)+(y1-y0)*(y1-y0))
               
        if (j==-2) then
           ! keep track of distance from trench along slab surfacein slab surface itself
           ! check to see if need to have a new cross section
           computed_depth(j)=0d0
        endif   !  j=-2
              
  
        if (j>=-2) then
           ! At or below top of slab (+ sediments)
           ! For j=0 to 10: find coordinates at 0, and 0.5, 1.5, 2.5, ..., 9.5 km below top of oceanic crust
           ! For j=-1: find coordinates of path in middle of sediments
           ! write(6,*) 'chains: j=',j,Dsed_at_trench

           ! An incoming plate has sediment thickness Dsed_at_trench (which may be 0)
           if (Dsed_at_trench>0) then
              zmid = -(y0+y1)*0.5d0
              ! assume linear thickness reduction until y=y_erosion_complete
              ! f reduces from 0 at trench to 1 when erosion is complete.
              ! sediment thickness reduces from Dsed_at_trench to Dsed_at_wedge 
              f = min(1d0,(zmid-trench_depth)/(y_erosion_complete-trench_depth))
              f = max(0d0,f)
              Dsed_here = Dsed_at_wedge + (1-f)*(Dsed_at_trench-Dsed_at_wedge)
              ! Take into account erosion of incoming pile of sediments. 
              depth_initial = Dsed_at_trench 
              final_depth = Dsed_at_wedge 
              depth_here = depth_initial*(1-f) + final_depth*f
              if (j==-2) then
                 ! path at the top of the sediments
                 depth_here = 0
              else if (j==-1) then
                 ! path in middle of sediments
                 depth_here = 0.5*Dsed_here
              else if (j==0) then
                 ! top of oceanic crust
                 depth_here = Dsed_here
              else if (j==1) then 
                 ! middle of upper volcanics
                 depth_here = Dsed_here + 0.15
              else if (j==2) then
                 ! middle of lower volcanics
                 depth_here = Dsed_here + 0.45
              else if (j==3) then
                 ! middle of dikes
                 depth_here = Dsed_here + 1.4
              else if (j.ge.4) then
                 ! in gabbros
                 depth_here = Dsed_here + (j-2) + 0.5
              endif
              computed_depth(j)=depth_here
              x2 = x0 + depth_here*(y1-y0)/d
              y2 = y0 - depth_here*(x1-x0)/d
           
              if (j.eq.0) then
                 top_oc(1,ip)=x2
                 top_oc(2,ip)=y2
              endif
          else
              ! No need to take into account sediments at trench
              write(6,*) 'PERROR(userout): sediment thickness'
              write(6,*) ' is zero: update!'
              call instop
              x2 = x0 + (j-0.5)*(y1-y0)/d
              y2 = y0 - (j-0.5)*(x1-x0)/d

          endif

       else if (j.lt.-2) then
          ! find coordinates at 0.5, 1.5, 2.5, ..., 9.5 km above the slab
          depth_here = j+2.5
          x2 = x0 + depth_here*(y1-y0)/d
          y2 = y0 - depth_here*(x1-x0)/d
          computed_depth(j) = depth_here

       endif

       ips = max(1,ip + ipa_slab(j) - 1)
       ! check to make sure point is within the box
       x2 = min(x2,xmax)
       x2 = max(x2,xmin)
       y2 = min(y2,ymax)
       y2 = max(y2,ymin)
       coor(1,ips) = x2
       coor(2,ips) = y2
       !if (j==0) write(6,*) x2,y2,ips
     enddo  ! end of i=1,npslab
  enddo  ! end of j=icmin,icmax

  ! write(6,'(''computed depths: '',21f8.2)') (computed_depth(j),j=icmin,icmax)

  open(97,file='top_of_oceanic_crust.dat')
  do i=1,npcurv
     write(97,*) top_oc(1,i),top_oc(2,i)
  enddo
  close(97)

  !call create_image_from_chains(kmesh,kprob,coor,11,npcurv,ipa_slab)

  ! now do the interpolation, first in particle paths
  !write(6,*) ' intcoor0: ',iinmap0(1:2)
  !write(6,*) 'coor: ',coor(1,3),coor(2,3)
  call intcoor(kmesh,kprob,isol(2),solint,coor,1,ncoor,2,iinmap0,map0)         
! iinmap0(2)=2
  !write(6,*) 'coor: ',coor(1,3),coor(2,3),solint(3)
  !call instop
 

  ! *** Output particle paths
  ! write(6,*) 'output for SZ: ',SZ_name
  write(rname,'(''_slabpaths.'',i3.3)') ioutputstep
  fname = SZ_name(1:nSZchar)//rname
  ! write(6,*) 'to slab paths file : ',fname
  open(11,file=fname)
  do j=icmin,icmax
     if (j>=0) then
        write(fname,'(''data/inslabT_'',i3.3,''.dat'')') j
        open(9,file=fname)
        write(fname,'(''data/inslabcoor_'',i3.3,''.dat'')') j
        open(10,file=fname)
     else 
        write(fname,'(''data/inslabT_'',i3.3,''.dat'')') 100-j
        open(9,file=fname)
        write(fname,'(''data/inslabcoor_'',i3.3,''.dat'')') 100-j
        open(10,file=fname)
     endif
     ! Just output the limited set of coordinates (from -10 to ~-240)
     do i=1,np_slab(j)
        ip = ip_slab(j)+i-1
        z = -coor(2,ip)
        x = coor(1,ip)
        y = coor(2,ip)
        p = get_pressure(x,-coor(2,ip),overriding_type,zmoho)
        write(9,*) solint(ip)+adiabat(x,-y),p
        write(10,*) coor(1,ip),coor(2,ip)
        ic = 100+j
        write(11,'(2f9.2,2f12.3,i5,i5,f12.3)') coor(1,ip),coor(2,ip), &
            &  solint(ip)+adiabat(x,-y),get_pressure(x,z,overriding_type,zmoho),ic,SZ_number,ss(i+islabstart)
     enddo
     close(9)
     close(10)
  enddo
  close(11)

  ! output nodal point information within pixel domain
  ! call output_nodal_info(kmesh,kprob,isol(2))

  ! output everything on a 3x3 grid
  ! dxpix = 3d0
  ! dypix = 3d0
  ! nxpix = int(xcmax-xcmin)
  ! nypix = int(ycmax-ycmin)
  ! do i=1,nxpix*nypix
  !    ipix(i) = 1
  ! enddo
  !call create_image_from_chains(kmesh,kprob,coor,11,npcurv,ipa_slab)
    dx=3d0
    dy=3d0
    ip=0
    ylmax = -1000
    xlmax = 0
    do iy=nint(ymin+dy/2),nint(ymax),nint(dy)
       y=iy*1.0_8
       ylmax = max(ylmax,y)
       do ix=nint(xmin+dx/2),nint(xmax),nint(dx)
          x=ix*1.0_8
          xlmax = max(x,xlmax)
          ip=ip+1
          if (ip.gt.NPMAX) stop 'too much for me NPMAX'
          coor(1,ip)=x
          coor(2,ip)=y
       enddo
    enddo
    if (first) write(99,'(''regular grid has spacing '',f5.1,''  with x from '',2f8.1,'' and y from '',2f8.1)') &
         &      dx,xmin+dx/2,xlmax,ymin+dy/2,ylmax

    ncoor=ip
    !write(6,*) ' intcoor2: ',iinmap2(1:2)
    call intcoor(kmesh,kprob,isol(2),solint,coor,1,ncoor,2,iinmap2,map2)         
!   iinmap2(2)=2
    write(fname,'(''T.'',i3.3)') ioutputstep
    open(9,file=fname)
    do ip=1,ncoor
       write(9,*) solint(ip)+adiabat(coor(1,ip),-coor(2,ip))
    enddo
    close(9)

   ! now interpolate solution at y=-240
    do i=1,nint(xlmax)
       coor(1,i)=i*1.0
       coor(2,i)=-240.0
    enddo
    !write(6,*) 'intcoor3: ',iinmap3(1:2)
    !write(6,*) nint(xlmax),coor(1,1),coor(2,1)
    call intcoor(kmesh,kprob,isol(2),solint,coor,1,nint(xlmax),2,iinmap3,map3)
!   iinmap3(2)=2
    write(fname,'(''T240.'',i3.3)') ioutputstep
    open(9,file=fname)
    do ip=1,nint(xlmax)
       write(9,*) ip*1.0,solint(ip)
    enddo
    close(9)

    nSZchar = len_trim(SZ_name)
    ! write(6,*) 'nSZchar: ',nSZchar, SZ_name
         
    write(rname,'(''_3x3.'',i3.3)') ioutputstep
    fname = SZ_name(1:nSZchar)//rname
    open(9,file=fname)
    do ip=1,ncoor
       x = coor(1,ip)
       y = coor(2,ip)
       ix = x - xcmin + 1
       iy = y - ycmin + 1
       ip1 = (iy-1)*nxpix + ix
       write(9,'(2f9.2,2f12.3,i5,i5)') coor(1,ip),coor(2,ip),solint(ip)+adiabat(x,-y), &
          &        get_pressure(x,-y,overriding_type,zmoho),ipix(ip1),SZ_number
    enddo
    close(9)
    first=.false.
         

    ioutputstep = nint(scalars(15))

else if (isequence==2) then
!  write(6,*) 'isequence=2'

!   ! Called upon initialization of kmesh/kprob/isol
!   ioutputstep=0
!   scalars(15)=ioutputstep
!   open(9,file='viscositylaw.nml')
!   read(9,NML=viscositylaw)
!   close(9)
!   ! set a few parameters for stress along shear zone
!   speed=rlcons(1) ! in cm/yr
!   slab_velocity_SI=speed*0.001/365.25/24/3600 ! in m/s

!   An_SZ=A_SZ**(-1.0_8/n_SZ)
!   edotn_SZ(1:10)=slab_velocity_SI/width_SZ(1:10)
!   write(6,*) 'edotn_SZ: ',edotn_SZ(1:2)
!   write(6,*) 'slab_velocity, edot: ',slab_velocity_SI,edotn_SZ(1:2)
!   edotn_SZ=edotn_SZ**(1.0_8/n_SZ)
!   z_tau_SZ(1)=rlcons(27)*1e3  ! z4 bottom of crust of overriding plate
! 
!   write(6,*) 'An_SZ ',An_SZ(1:2)
!   write(6,*) 'E_SZ  ',E_SZ(1:2)
!   write(6,*) 'edotn_SZ: ',edotn_SZ(1:2)
!   if (shearstresstest) then
!      muprime_SZ(1:2)=0.03
!      edotn_SZ(1:2)=1e-12
!      edotn_SZ=edotn_SZ**(1.0_8/n_SZ)
!      call do_slabT(1,kmesh,kprob,isol(2),iuser_here,user_here,nint(scalars(15)))
!      write(6,*) 'muprime_SZ: ',muprime_SZ
!      call instop
!   endif
    

    !call instop
    call inituserpoints

    call outputcurves

    if (isequence>=51.or.isequence<=54) then
!  write(6,*) 'isequence=51-54'
       inquire(file="cian_velocities.dat",exist=UVcian_bc)
       write(6,*) 'UVcian: ',UVcian_bc
       if (UVcian_bc) then
            call system("cat cian_velocities.dat | wc -l > N.dat")
            open(10,file='N.dat')
            read(10,*) NUVcian
            if (NUVcian>1001) then
               write(6,*) 'common cian small: ',NUVcian
               call instop
            endif
            open(10,file='cian_velocities.dat')
            do i=1,NUVcian
               read(10,*) (UVcian(j,i),j=1,6)
            enddo
            UVcian(3:6,:)=UVcian(3:6,:)*2.3716014545*0.5233 ! convert to sepran non-dim
            close(10)
            do i=1,NUVcian
              ucc=UVcian(3,i)
              vcc=UVcian(4,i)
              xcc=UVcian(1,i)
              ycc=UVcian(2,i)
              uc=funcbc(51,xcc,ycc,0d0)
              vc=funcbc(52,xcc,ycc,0d0)
              vels=sqrt(uc*uc+vc*vc)
              write(6,'(8e15.7)') xcc,ycc,ucc,uc,ucc-uc,vcc,vc,vcc-vc
            enddo
            !call instop
       endif
   endif

else if (isequence==4) then
!  write(6,*) 'isequence=4'
   ! extract temperature along the slab surface to be used in shear heating
!  call do_slabT(2,kmesh,kprob,isol(2),iuser_here,user_here,nint(scalars(15)))

else if (isequence==7) then
!  write(6,*) 'isequence=7'

   if (steady_state==1) return
   ! compute CFL timestep and set time integration parameters
   resolution_min = rlcons(17)
   ! velocity_max = rlcons(18)
   velocity_max = rlcons(36)
   velocity_max_dim = rlcons(1)
   velocity_scale = rlcons(19)
   time_scale = rlcons(20)
   cfl_fac = rlcons(21)
   tnow = scalars(5)
   tnext = scalars(7)
   tnextoutput = scalars(13)
   toutputstep = scalars(9)
   ioutputstep = nint(scalars(15))

   dtmain = cfl_fac*resolution_min/velocity_max
   if (tnow+dtmain>tnextoutput) then
      dtmain = tnextoutput - tnow
      do_output = 1
      ioutputstep = ioutputstep + 1
      tnextoutput = tnextoutput + toutputstep
      scalars(13) = tnextoutput
   else
      do_output = 0
   endif
   scalars(6) = dtmain
   scalars(14) = do_output
   scalars(15) = ioutputstep
   tnext = tnow + dtmain
   scalars(7) = tnext
   write(6,'(''resolution_min = '',f6.2,''  velocity_max = '',f6.2,'' ('',f6.2,'' mm/yr)'')') & 
       & resolution_min,velocity_max,velocity_max_dim
   write(6,'(''Tnow = '',f8.2,'' ('',f8.2,'' Myr)'',$)') tnow, tnow/time_scale
   write(6,'('';   Time step is '',f8.2,'' ('',f8.4,'' Myr)'')') dtmain,dtmain/time_scale

else if (isequence.eq.10) then
   write(6,*) 'isequence=10'

   ! advance timestep

endif

99    format(5f17.7)
end


subroutine findstressprojection(np,coor,stresstensor,angle)
implicit none
integer :: np
real(kind=8) :: coor(2,*),stresstensor(np,5),angle(np)
integer :: i
real(kind=8),dimension(2) :: x1,x2,x3,normal,tangent
real(kind=8) :: dx,dy,s,angleh,sxx,sxy,syy,st,sn

write(6,*) 'np: ',np
do i=1,np-2
   x1=coor(:,i)
   x2=coor(:,i+1)
   x3=coor(:,i+2)
   dx=x3(1)-x1(1)
   dy=x3(2)-x1(2)
   s=sqrt(dx*dx+dy*dy)
   tangent(1)=x3(1)-x1(1)
   tangent(2)=x3(2)-x1(2)
   normal(1)=-tangent(2)
   normal(2)=tangent(1)
   tangent=tangent/s
   normal=normal/s
   angleh=atan2(tangent(2),tangent(1))*180.0_8/3.1415926
   sxx=stresstensor(i+1,1)
   syy=stresstensor(i+1,2)
   sxy=stresstensor(i+1,3)
   st=(sxx-syy)*normal(1)*normal(2)+sxy*(normal(2)*normal(2)-normal(1)*normal(1))
   sn=sxx*normal(1)*normal(1)+2*sxy*normal(1)*normal(2)+syy*normal(2)*normal(2)
   write(6,'(''x,n,s: '',2e15.7,5x,f12.3,6e15.7)') x2(1:2),angleh,sxx,syy,sxy,st,sn
   stresstensor(i+1,4)=st
   stresstensor(i+1,5)=sn
   angle(i+1)=angleh
enddo

end subroutine findstressprojection
