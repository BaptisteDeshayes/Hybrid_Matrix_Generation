#!/bin/bash
#SBATCH --job-name=GROVER_QA
#SBATCH --array=1-4
#SBATCH --output=job-grover-%a.out
#SBATCH --error=job-grover-%a.err
#SBATCH --partition=COMPUTE-SHORT
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --time=04:00:00
#SBATCH --mem=32G
#SBATCH --mail-type=end
#SBATCH --mail-user=deshayes@lipn.univ-paris13.fr

# ============================================================
# Aller dans le dossier de soumission
# ============================================================
cd $SLURM_SUBMIT_DIR

# ============================================================
# Environnement (aligné avec ta machine)
# ============================================================

# Initialisation conda pour bash non-interactif
source ~/miniconda3/etc/profile.d/conda.sh

# Activation de l'environnement
conda activate qaoa_env


# ============================================================
# Debug
# ============================================================
echo "Hostname: $(hostname)"
echo "PWD: $(pwd)"
echo "Job array task: $SLURM_ARRAY_TASK_ID"
echo "Python: $(which python)"


# ============================================================
# Lancement Grover
# ============================================================

for i in {0..24}; do
    FILE="../../../instances/pricing_test/pricing_d$((25*SLURM_ARRAY_TASK_ID))_${i}.lp"
    echo "Processing $FILE"
    srun python MultiGroverTest.py "$FILE" "output_grover${SLURM_ARRAY_TASK_ID}.csv"
done

echo "Job terminé."
