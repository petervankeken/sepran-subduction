      implicit none
      integer age,iy
      real*8 age_d,akappa,denom,Tmantle,rerf,depth,T
      character*80 fname
 
      Tmantle=1450
      do age=10,200,10
        write(fname,'(''HS.'',i3.3)') age
        open(9,file=fname)
        age_d=365.24*24.*3600.*age*1e6
        akappa=3.3d0/(3300d0*1250d0)
 
        denom=2.*dsqrt(akappa*age_d)/1000.
        do iy=5,250,5
           depth = iy*1d0/denom
           T=Tmantle*rerf(depth)
           write(9,*) T,iy
        enddo
      
      enddo

      end

c *************************************************************
c *   RERF
c *   Calculate the error function. From numerical recipes
c *************************************************************
      real*8 function rerf(x)
      implicit none
      real*8 x
      integer iret
      real*8 delx,x0,x1,xx

      if (x.gt.4.) then
            rerf=1.
            goto 20
      endif
         iret=0
         rerf=0.
         delx=0.001
         x0=0.
10       x1=x0+delx
         if(x1.gt.x) then
            x1=x
            iret=1
         endif
         xx=(x0+x1)/2.
         rerf=rerf+dexp(-xx*xx)*(x1-x0)
         if(iret.eq.1) then
            rerf=rerf*2./dsqrt(3.1415926535d0)
            goto 20
         endif
         x0=x1
         goto 10
c
20     return
         end
