#!/bin/bash
#SBATCH --job-name=GROVER_16V1
#SBATCH --array=0-50   # ⚠️ à ajuster selon le nombre de fichiers
#SBATCH --output=job-grover-%a.out
#SBATCH --error=job-grover-%a.err
#SBATCH --partition=COMPUTE-SHORT
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --time=04:00:00
#SBATCH --mem=32G
#SBATCH --mail-type=end
#SBATCH --mail-user=deshayes@lipn.univ-paris13.fr

cd $SLURM_SUBMIT_DIR

source ~/miniconda3/etc/profile.d/conda.sh
conda activate qaoa_env

echo "Hostname: $(hostname)"
echo "PWD: $(pwd)"
echo "Task ID: $SLURM_ARRAY_TASK_ID"

# ============================================================
# Liste des fichiers pricing_16.v1*.lp
# ============================================================

FILES=(pricing_test/pricing_16*.lp)

# sécurité : éviter un dépassement d'index
if [ $SLURM_ARRAY_TASK_ID -ge ${#FILES[@]} ]; then
    echo "Task ID $SLURM_ARRAY_TASK_ID hors limite (${#FILES[@]} fichiers)."
    exit 0
fi

FILE="${FILES[$SLURM_ARRAY_TASK_ID]}"

echo "Processing file: $FILE"

srun python MultiGroverTest2.py "$FILE"

echo "Done."
