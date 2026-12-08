integer :: rock,ic,SZtype,profile
real :: x,z,p,t,h2o,vp,vs,vpvs,dvp,xh2o,melt

do i=1,1616
   read(5,*) x,z,rock,p,t,h2o,vp,vs,vpvs,ic,dvp,xh2o,melt,SZtype,profile
   write(6,'(2f8.2,i4,6f8.3,i4,3f8.3,2i4)') x,z,rock,p,t,h2o,vp,vs,vpvs,ic,dvp,xh2o,melt,SZtype,profile
enddo

end
