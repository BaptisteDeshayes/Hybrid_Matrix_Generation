#!/bin/bash
#SBATCH --job-name=fatmulti0

##SBATCH --nodes=1-1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=40
#SBATCH --ntasks=1 
#SBATCH --partition=COMPUTE-SHORT
#SBATCH --mail-type=end
#SBATCH --mail-user=enribet90@gmail.com
#SBATCH --output=/home/dist/enrico.bettiol.1/sd_nlp/trunk/CP/fatsonet/solvers_fat_a_freccia/MAGIoutput/fat_multi0_OUTPUT.txt
#SBATCH --error=/home/dist/enrico.bettiol.1/sd_nlp/trunk/CP/fatsonet/solvers_fat_a_freccia/MAGIoutput/fat_multi0_ERROR.txt

srun python3.7 ./supervisor_MULTI_00.py

