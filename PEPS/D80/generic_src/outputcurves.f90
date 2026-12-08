subroutine outputcurves
use control
use sepmodulemain
use sepmodulekmesh
implicit none
integer,parameter :: NUM=10000
real(kind=8) :: funcx(NUM),funcy
integer :: icurve,idum,icurvs(2),i
character(len=80) :: fname
  
call system("mkdir -p mesh")
xgridmin=1e5
xgridmax=-1e5
ygridmin=1e5
ygridmax=-1e5
do icurve=1,ncurvs
   icurvs(1)=0
   icurvs(2)=icurve
   call compcr(-1,kmesh,kprob,idum,0,icurvs,funcx,funcy)
   write(fname,'(''mesh/curve_'',i3.3)') icurve
   open(9,file=fname)
   do i=1,int(funcx(5)),2
      write(9,*) funcx(5+i),funcx(6+i)
      xgridmin = min(xgridmin,funcx(5+i))
      xgridmax = max(xgridmax,funcx(5+i))
      ygridmin = min(ygridmin,funcx(6+i))
      ygridmax = max(ygridmax,funcx(6+i))
   enddo
   close(9)
enddo     
end subroutine outputcurves

