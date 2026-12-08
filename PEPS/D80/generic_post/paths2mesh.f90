program paths2mesh
implicit none
integer, parameter :: NSLAB=20000
real,dimension(2,NSLAB) :: coorslab,coormesh,coor
real,dimension(NSLAB) :: p,t,s,h2o
integer, dimension(NSLAB) :: pathnumber,fac,rt,ipelem
integer,dimension(6*NSLAB) :: kmeshc
integer :: npoint,ipath,ip,ipathnow,nrow,ncol,nelem
integer :: pathstart(20),pathlength(20),ipl(4),ipc,icol,ielem,icoor,irow,endpoint(21),ncoor
real :: x,y,a,b,ds,dt,dx,dy,layerthickness(5),x0,y0,SZsed
character*80 :: fname
integer :: SZnumber

! We have following slab paths for output:   99 101 102 103 104 105 106 107 108 109 110 (11 in total)

open(9,file='SZ.info')
read(9,*) SZnumber,SZsed
close(9)



!   316.7399902 -144.0299988 505 4.452000141 1063 93 343.5840149 0 11
!         x          y       RT     P         T   is   s        h2o facies 
ip=1
ipathnow=-1
ipath=0
pathlength=0
do
   read(5,*,end=900) coorslab(1,ip),coorslab(2,ip),rt(ip),p(ip),t(ip), &
                     pathnumber(ip),s(ip),h2o(ip),fac(ip)
   write(6,*) 'ip,ipath: ',ip,ipath,pathnumber(ip)
!   *** ignore portion above sediments; is=99 for seds; 101 for volcanics
   if (pathnumber(ip) > 98 .and. pathnumber(ip) < 111) then
      if (ipathnow /= pathnumber(ip)) then
!        found new slab
         ipathnow = pathnumber(ip)
         ipath=ipath+1
         pathstart(ipath)=ip
      endif
      pathlength(ipath)=pathlength(ipath)+1
      ip=ip+1
   endif
enddo

900 continue
write(6,*) 'Found ',ipath,' number of paths (should be 11)'
write(6,'(''starting positions: '',20i10,:)') (pathstart(ip),ip=1,ipath)
write(6,'(''path lengths      : '',20i10,:)') (pathlength(ip),ip=1,ipath)
nrow=minval(pathlength(1:ipath))
ncol=ipath
write(6,*) ' nrow = ',nrow,ncol

layerthickness(1)=SZsed
! upper volcanics
layerthickness(2)=0.3
! lower volcanics
layerthickness(3)=0.3
! sheeted dikes
layerthickness(4)=1.4
! rest
layerthickness(5)=1.0

! Make first row in slab
!   1  2
!   3  4
!   5  6
!    ...
!   N-1 N  
irow=1
! seds
icoor=0
ipc=0
ielem=0
write(fname,'(i2.2,''_points.dat'')') SZnumber
open(8,file=fname)
do icol=1,ncol
   !   center point of rectangular element
   ip=pathstart(icol)
   !   half length of element
   x0=coorslab(1,ip)
   y0=coorslab(2,ip)
   write(8,*) x0,y0
   dx=coorslab(1,ip+1)-x0
   dy=coorslab(2,ip+1)-y0
   ds=0.5*sqrt(dx*dx+dy*dy)
   dt=0.5*layerthickness(min(5,icol))
   if (icol == 1) then
!     *** top row in element
      icoor=icoor+1
      ipl(1)=icoor
      coor(1,icoor)=x0
      coor(2,icoor)=y0+dt
      icoor=icoor+1
      ipl(2)=icoor
      endpoint(icol)=icoor
      coor(1,icoor)=x0+ds
      coor(2,icoor)=y0+dt
!     *** bottom row in element
      icoor=icoor+1
      ipl(3)=icoor
      coor(1,icoor)=x0
      coor(2,icoor)=y0-dt
      icoor=icoor+1
      ipl(4)=icoor
      endpoint(icol+1)=icoor
      coor(1,icoor)=x0+ds
      coor(2,icoor)=y0-dt
    else 
      ipl(1)=icoor-1
      ipl(2)=icoor
      icoor=icoor+1
      ipl(3)=icoor
      coor(1,icoor)=x0
      coor(2,icoor)=y0-dt
      icoor=icoor+1
      ipl(4)=icoor
      endpoint(icol+1)=icoor
      coor(1,icoor)=x0+ds
      coor(2,icoor)=y0-dt
    endif
!   *** First triangle
    ielem=ielem+1
    kmeshc(ipc+1)=ipl(1)
    kmeshc(ipc+2)=ipl(2)
    kmeshc(ipc+3)=ipl(3)
    ipelem(ielem)=ip
!   *** Second triangle
    ielem=ielem+1
    kmeshc(ipc+4)=ipl(2)
    kmeshc(ipc+5)=ipl(3)
    kmeshc(ipc+6)=ipl(4)
    ipelem(ielem)=ip
    ipc=ipc+6
enddo

!  *** subsequent  rows
do irow=2,nrow-1
  do icol=1,ncol
   !   center point of rectangular element
   ip=pathstart(icol)+irow-1
   !   length of element
   x0=coorslab(1,ip)
   y0=coorslab(2,ip)
   write(8,*) x0,y0
   dx=coorslab(1,ip+1)-x0
   dy=coorslab(2,ip+1)-y0
   ds=0.5*sqrt(dx*dx+dy*dy)
   dt=0.5*layerthickness(min(5,icol))
   if (icol == 1) then
!     *** top row in element
      ipl(1)=endpoint(icol)
      icoor=icoor+1
      ipl(2)=icoor
      endpoint(icol)=icoor
      coor(1,icoor)=x0+ds
      coor(2,icoor)=y0+dt
!     *** bottom row in element
      ipl(3)=endpoint(icol+1)
      icoor=icoor+1
      ipl(4)=icoor
      endpoint(icol+1)=icoor
      coor(1,icoor)=x0+ds
      coor(2,icoor)=y0-dt
    else 
      ipl(1)=endpoint(icol)
      ipl(2)=icoor
      ipl(3)=endpoint(icol+1)
      icoor=icoor+1
      ipl(4)=icoor
      coor(1,icoor)=x0+ds
      coor(2,icoor)=y0-dt
      endpoint(icol+1)=icoor
    endif
!   *** First triangle
    ielem=ielem+1
    kmeshc(ipc+1)=ipl(1)
    kmeshc(ipc+2)=ipl(2)
    kmeshc(ipc+3)=ipl(3)
    ipelem(ielem)=ip
!   *** Second triangle
    ielem=ielem+1
    kmeshc(ipc+4)=ipl(2)
    kmeshc(ipc+5)=ipl(3)
    kmeshc(ipc+6)=ipl(4)
    ipelem(ielem)=ip
    ipc=ipc+6
  enddo
enddo
close(8)
ncoor=icoor

write(6,*) 'Number of elements in ',nrow-2,' rows: ',ielem
write(6,*) 'Number of points : ',ncoor
write(6,'(''starting points of next column: '',12i5)') (endpoint(icol),icol=1,ncol+1)
nelem=ielem

write(fname,'(i2.2,''_elements.dat'')') SZnumber
open(9,file=fname)
write(fname,'(i2.2,''_elementvalues.dat'')') SZnumber
open(10,file=fname)
write(fname,'(i2.2,''_coor.dat'')') SZnumber
open(11,file=fname)
do ip=1,ncoor
   write(11,*) coor(1,ip),coor(2,ip)
enddo
close(11)
do ielem=1,nelem
   ip=(ielem-1)*3
   write(9,*) coor(1,kmeshc(ip+1)),coor(2,kmeshc(ip+1))
   write(9,*) coor(1,kmeshc(ip+2)),coor(2,kmeshc(ip+2))
   write(9,*) coor(1,kmeshc(ip+3)),coor(2,kmeshc(ip+3))
   write(9,*) coor(1,kmeshc(ip+1)),coor(2,kmeshc(ip+1))
   write(9,'(''>'')')
   ip=ipelem(ielem)
   write(10,*) coorslab(1,ip),coorslab(2,ip),rt(ip),p(ip),t(ip), &
                     pathnumber(ip),s(ip),h2o(ip),fac(ip)
enddo
close(9)
close(10)

end program paths2mesh
