#!/bin/bash -l
# Run one thesis_plots chapter script inside a container.
#   cd ~/VisHD && sbatch --mem=150G --time=3:00:00 thesis_plots/run_thesis.slurm scripts/ch3_2_overview.R
# ($1 = path relative to ~/VisHD/thesis_plots). Scripts needing spicyR use the
# Bioconductor devel image (as 10.7.2.spicyR_test.R did):
#   IMAGE=docker://bioconductor/bioconductor_docker:devel-R-4.6.1 sbatch ...
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=100G
#SBATCH --time=2:00:00
#SBATCH --job-name=thesis_plots
#SBATCH --output=slurmout/thesis_plots-%j.out
#SBATCH --account=pawsey1172
#SBATCH --partition=work

dir="${MYSCRATCH}"
image="${IMAGE:-docker://swweng/spatial:4.5v6}"
module load singularity/4.3.5-slurm
cd ${dir}
imagename=${image##*/}
imagename=${imagename/:/_}.sif
tmp_dir="/tmp/tmp_$USER"; mkdir -p $tmp_dir

srun -N 1 -n 1 -c $SLURM_CPUS_PER_TASK \
  singularity exec -c -B ${tmp_dir}:/tmp -B ${dir}:$HOME -B ${tmp_dir}:/var \
  ${imagename} Rscript ~/VisHD/thesis_plots/$1
