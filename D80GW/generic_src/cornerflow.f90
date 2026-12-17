! ****************************************************
! *     CORNERFLOW
! *
! *     Sepran application to calculate thermal structure of
! *     a subduction zone. This particular example for Nicaragua
! *     a la Peacock.
! *   
! *     Main program: replaces sepcomp. Purpose: increase buffer
! *                   size so that we can use bigger grids and
! *                   link user defined functions to computational part.
! *
! *     Link this program with: seplink cornerflow
! *     PvK 102200
! *************************************************************
program cornerflow
implicit none
    
call startsepran
call sepcompmain
  
end

