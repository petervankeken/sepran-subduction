#!/bin/bash
#SBATCH --job-name=SZNAME
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --exclude=n00[1-3]
module purge
module netcdf/4.9.2-gnu12 petsc/3.25.5/own_openmpi/gnu12-large-blis sepran/1020/gnu12/own_openmpi/petsc3.25.5_O2-large-blis
cp cornerflow.in cornerflow_steady.in
../generic_post/doit_iso_s
../generic_post/doit_Ol_s
../generic_post/doit_Ol_td
