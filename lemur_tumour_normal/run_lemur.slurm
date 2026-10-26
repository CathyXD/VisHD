#!/bin/bash -l
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=230G
#SBATCH --time=5:00:00
#SBATCH --job-name=lemur_tn
#SBATCH --output="lemur_tumour_normal/slurmout/lemur-%j.out"
#SBATCH --mail-user=Sirui.Weng@petermac.org
#SBATCH --mail-type=ALL
#SBATCH --account=pawsey1172
#SBATCH --partition=work

dir="${MYSCRATCH}"
image="docker://swweng/spatial:4.5v6"

module load singularity/4.1.0-slurm

mkdir -p $dir
cd ${dir}

imagename=${image##*/}
imagename=${imagename/:/_}.sif

tmp_dir="/tmp/tmp_$USER"
mkdir -p $tmp_dir

# install lemur on first run (to the custom library)
singularity exec -c -B ${dir}:$HOME ${imagename} Rscript -e 'lib <- path.expand("~/R_Library/4.5"); if (!requireNamespace("lemur", lib.loc = lib, quietly = TRUE)) { if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org"); BiocManager::install(c("lemur", "harmony", "uwot"), lib = lib, update = FALSE, ask = FALSE) }'

srun -N $SLURM_JOB_NUM_NODES -n $SLURM_NTASKS -c $SLURM_CPUS_PER_TASK \
  singularity exec -c \
  -B ${tmp_dir}:/tmp \
  -B ${dir}:$HOME \
  -B ${tmp_dir}:/var \
  ${imagename} \
  Rscript ~/VisHD/lemur_tumour_normal/lemur_tumour_normal.R
