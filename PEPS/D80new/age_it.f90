program age_it
implicit none
real :: final_age,integration_time

read(5,*) final_age,integration_time

write(6,*) (final_age-integration_time)*19.11
end program age_it
