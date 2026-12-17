      SUBROUTINE spline(x,y,n,yp1,ypn,y2)
      INTEGER n,NMAX
      REAL*8 yp1,ypn,x(n),y(n),y2(n)
      PARAMETER (NMAX=500)
      INTEGER i,k
      REAL*8 p,qn,sig,un,u(NMAX)
      if (yp1.gt..99e30) then
        y2(1)=0.
        u(1)=0.
      else
        y2(1)=-0.5
        u(1)=(3./(x(2)-x(1)))*((y(2)-y(1))/(x(2)-x(1))-yp1)
      endif
      do 11 i=2,n-1
        sig=(x(i)-x(i-1))/(x(i+1)-x(i-1))
        p=sig*y2(i-1)+2.
        y2(i)=(sig-1.)/p
        u(i)=(6.*((y(i+1)-y(i))/(x(i+
     *1)-x(i))-(y(i)-y(i-1))/(x(i)-x(i-1)))/(x(i+1)-x(i-1))-sig*
     *u(i-1))/p
11    continue
      if (ypn.gt..99e30) then
        qn=0.
        un=0.
      else
        qn=0.5
        un=(3./(x(n)-x(n-1)))*(ypn-(y(n)-y(n-1))/(x(n)-x(n-1)))
      endif
      y2(n)=(un-qn*u(n-1))/(qn*y2(n-1)+1.)
      do 12 k=n-1,1,-1
        y2(k)=y2(k)*y2(k+1)+u(k)
12    continue
      return
      END

C  (C) Copr. 1986-92 Numerical Recipes Software '%1&9p#!.
      SUBROUTINE splint(xa,ya,y2a,n,x,y)
      INTEGER n,i
      REAL*8 x,y,xa(n),y2a(n),ya(n)
      INTEGER k,khi,klo
      REAL*8 a,b,h,ydum
      save a,b,h,ydum

      a=0d0
      b=0d0
      h=0d0

c     write(6,*) 'xa in splint: ',(xa(i),i=1,6),n
      klo=1
      khi=n
1     if (khi-klo.gt.1) then
        k=(khi+klo)/2
        if(xa(k).gt.x)then
          khi=k
        else
          klo=k
        endif
      goto 1
      endif

      h=xa(khi)-xa(klo)

      if (h.eq.0.) stop 'bad xa input in splint'

      a=(xa(khi)-x)/h
      b=(x-xa(klo))/h
c     write(6,*) 'a,b: ',a,b

      y=a*ya(klo)+b*ya(khi)
     v     + ((a**3d0-a)*y2a(klo)+(b**3d0-b)*y2a(khi))
     v       *(h**2d0)/6d0

      ydum=a*ya(klo)
c     write(6,*) 'ydum1: ',ydum
      ydum=ydum+b*ya(khi)
c     write(6,*) 'ydum2: ',ydum,b,ya(khi)
      y=ydum
      ydum=(a**3-a)*y2a(klo)
c     write(6,*) 'ydum3: ',ydum
      ydum=ydum+(b**3-b)*y2a(khi)
c     write(6,*) 'ydum4: ',ydum
      ydum = ydum*(h**2)/6.
c     write(6,*) 'ydum5: ',ydum
      y = y+ydum
c     write(6,*) 'khi: ',khi,klo,xa(khi),xa(klo),ydum

c     write(6,*) 'y: ',y

      return
      END
C  (C) Copr. 1986-92 Numerical Recipes Software '%1&9p#!.
      SUBROUTINE XERBLA ( SRNAME, INFO )
*     ..    Scalar Arguments ..
      INTEGER            INFO
      CHARACTER*6        SRNAME
*     ..
*
*  Purpose
*  =======
*
*  XERBLA  is an error handler for the Level 2 BLAS routines.
*
*  It is called by the Level 2 BLAS routines if an input parameter is
*  invalid.
*
*  Installers should consider modifying the STOP statement in order to
*  call system-specific exception-handling facilities.
*
*  Parameters
*  ==========
*
*  SRNAME - CHARACTER*6.
*           On entry, SRNAME specifies the name of the routine which
*           called XERBLA.
*
*  INFO   - INTEGER.
*           On entry, INFO specifies the position of the invalid
*           parameter in the parameter-list of the calling routine.
*
*
*  Auxiliary routine for Level 2 Blas.
*
*  Written on 20-July-1986.
*
*     .. Executable Statements ..
*
      WRITE (*,99999) SRNAME, INFO
*
      STOP
*
99999 FORMAT ( ' ** On entry to ', A6, ' parameter number ', I2,
     $         ' had an illegal value' )
*
*     End of XERBLA.
*
      END
