#!/bin/bash
#SBATCH --job-name=US_R-INT
#SBATCH --output=%j.out
#SBATCH --error=%j.err
#SBATCH --partition=emedio
#SBATCH --qos=thin_emedio
#SBATCH --nodes=1
#SBATCH --ntasks=36              # one MPI task per umbrella window
#SBATCH --cpus-per-task=1
#SBATCH --time=3-00:00:00        # 25 000 steps x ~2.3 s ~ 16 h

module load impi/2018.3.222 intel/2018.3.222 mkl/2018.3.222 pgi amber/18_cuerda
ulimit -s unlimited
export I_MPI_COMPATIBILITY=3

# 1) equilibration, 5 ps per window (5 000 steps)
srun sander.MPI -ng 36 -groupfile groupfile_eq
# 2) production, 20 ps per window (20 000 steps), starts from w<i>/eq.rst7
srun sander.MPI -ng 36 -groupfile groupfile_prod
