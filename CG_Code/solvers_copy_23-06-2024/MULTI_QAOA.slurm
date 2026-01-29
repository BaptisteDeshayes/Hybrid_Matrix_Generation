#!/bin/bash
#SBATCH --job-name=CQ_QAOA_MULTI
#SBATCH --array=16-25
#SBATCH --output=job_qaoa-%a.out
#SBATCH --error=job_qaoa-%a.err
#SBATCH --partition=COMPUTE-SHORT
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mail-type=end
#SBATCH --mail-user=deshayes@lipn.univ-paris13.fr

# Aller dans le dossier de soumission
cd $SLURM_SUBMIT_DIR

# Charger CPLEX si nécessaire (si un module existait)
# module load cplex  # Désactivé car module non disponible

# Définir LD_LIBRARY_PATH pour que le binaire trouve les libs CPLEX et Concert
export LD_LIBRARY_PATH=/home/dist/deshayes/cplex/cplex/lib/x86-64_linux/static_pic:$LD_LIBRARY_PATH
export LD_LIBRARY_PATH=/home/dist/deshayes/cplex/concert/lib/x86-64_linux/static_pic:$LD_LIBRARY_PATH

# Affichage pour debug
echo "Hostname: $(hostname)"
echo "PWD: $(pwd)"
echo "Running job array task: $SLURM_ARRAY_TASK_ID"

# Lancer le solver
VERSION=6
REPEAT=1
for ((j=1; j<=REPEAT; j++)); do
	for ((i=1; i<=VERSION; i++)); do
		echo "Running version: $i/$VERSION for array task: $SLURM_ARRAY_TASK_ID"
		srun ./cpsolver  ../../instances/sonet/slimsonet/ins.$SLURM_ARRAY_TASK_ID.v${i}_nc_qc.lp ../../instances/blocks/separatesonets/ins.$SLURM_ARRAY_TASK_ID.v${i}_nc_qc.txt ../output/magi_output/multi_qaoa_multicol_ins.$SLURM_ARRAY_TASK_ID.csv 1 1 0 1 0 0 0 0 0 0 ../../instances/sonet/arrow_fat_mu/ins.$SLURM_ARRAY_TASK_ID.v${i}_nc_qc_arrow_0.lp
	done
done


