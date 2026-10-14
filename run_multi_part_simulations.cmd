#!/bin/sh
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=96
#SBATCH --mem-per-cpu=1024M
#SBATCH --time=0:30:00
#SBATCH --export=ALL
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your@email.com
module load moddev/python/3.12.6
source activate test1
cd ~/gemstones/
srun python multi_part_simulations.py $SLURM_CPUS_PER_TASK