program interpret_water
integer,parameter :: N=56
integer :: i,j,SZtype
real :: H2Os(N),H2Oc(N),H2Og(N),H2Om(N),H2Ot(N)


do i=1,N
   read(5,*) SZtype,H2Os(i),H2Oc(i),H2Og(i),H2Om(i)
enddo

write(6,'(4f8.3)') minval(H2Os),minval(H2Oc),minval(H2Og),minval(H2Om)
write(6,'(4f8.3)') maxval(H2Os),maxval(H2Oc),maxval(H2Og),maxval(H2Om)
write(6,'(4f8.3)') sum(H2Os)/N,sum(H2Oc)/N,sum(H2Og)/N,sum(H2Om)/N

end

