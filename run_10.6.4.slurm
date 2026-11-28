#!/bin/bash -l
# Per-sample COZI:   sbatch run_10.6.2.slurm                         (array 1-8; needs run_10.6.1.slurm + 10.3 done; imports 10.6.2)
# Compare:           sbatch --dependency=afterok:<jid> --array=1 run_10.6.4.slurm compare
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=2:00:00
#SBATCH --job-name=cozi_struct
#SBATCH --array=1-8
#SBATCH --output="slurmout/10.6.4.COZI_structure-%j-%a.out"
#SBATCH --mail-user=Sirui.Weng@petermac.org
#SBATCH --mail-type=ALL
#SBATCH --account=pawsey1172
#SBATCH --partition=work

source ${MYSOFTWARE}/miniconda3/bin/activate /scratch/pawsey1172/sweng/conda/envs/cozi

arg="${1:-$SLURM_ARRAY_TASK_ID}"
python ${MYSCRATCH}/VisHD/10.6.4.COZI_structure.py "$arg"
