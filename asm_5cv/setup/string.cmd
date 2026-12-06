#!/bin/bash
#SBATCH --job-name=asm_R-INT
#SBATCH --output=%j.out
#SBATCH --error=%j.err
#SBATCH --partition=emedio
#SBATCH --qos=thin_emedio
#SBATCH --nodes=1
#SBATCH --ntasks=36              # one MPI task per string node (one full thin node)
#SBATCH --cpus-per-task=1
#SBATCH --time=30-00:00:00       # maximum of the thin_emedio QoS

# Amber build with the string-amber ASM implementation (STRING file), as used for this run
module load impi/2018.3.222 intel/2018.3.222 mkl/2018.3.222 pgi amber/18_cuerda
ulimit -s unlimited
export I_MPI_COMPATIBILITY=3     # needed by the string code

DIR=$(pwd)
rm -rf results
mkdir results
bash in.sh

srun sander.MPI -ng 36 -groupfile ${DIR}/group_file
