#!/bin/bash
#SBATCH --job-name=09_Colombia_Ecuador
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --partition=new
module purge
module load netcdf/4.9.2-gnu12 petsc/3.26.2/own_openmpi/gnu12-large sepran/1020/gnu12/own_openmpi/petsc3.26.2-large
#../mysepmesh < sepmesh.in > sepmesh.out
cp cornerflow.in cornerflow_steady.in
../generic_post/doit_iso_s
../generic_post/doit_Ol_s
../generic_post/doit_Ol_td
