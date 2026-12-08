      program gdh1
      character*80 header1, header2,rest,pfile
      real*4 temp(700,100)
      integer i,age

      open(9,file='GDH1.all')

      do i=1,41
         read(9,*) header1
         read(9,*) header2
c        read(header1,'(a44,i13)') rest,age
c        write(6,*) rest,age
         age = (i-1)*5
         ip=1
         do j=1,61
            read(9,*) depth,(temp(k,i),k=ip,ip+9)
            ip=ip+10
         enddo
         write(pfile,'(''temp'',i3.3,''.dat'')') age
         write(6,*) 'pfile: ',pfile
         open(10,file=pfile)
         do j=1,201
            write(10,*) temp(j,i),j-1
         enddo
         close(10)

      enddo
      end
c         1         2         3         4    V    
c123456789012345678901234567890123456789012341234567890123
c OCEANIC GEOTHERM FILENAME = GDH2.out  AGE =		 0.YRS
