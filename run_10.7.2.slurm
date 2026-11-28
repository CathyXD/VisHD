#!/bin/bash -l
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=100G
#SBATCH --time=3:00:00
#SBATCH --job-name=spicyR
#SBATCH --output="slurmout/10.7.2.spicyR_test-%j.out"
#SBATCH --mail-user=Sirui.Weng@petermac.org
#SBATCH --mail-type=ALL
#SBATCH --account=pawsey1172
#SBATCH --partition=work

dir="${MYSCRATCH}"
image="docker://bioconductor/bioconductor_docker:devel-R-4.6.1"

module load singularity/4.3.5-slurm

mkdir -p $dir
cd ${dir}

imagename=bioconductor_docker_devel-R-4.6.1.sif

tmp_dir="/tmp/tmp_$USER"
mkdir -p $tmp_dir

srun -N $SLURM_JOB_NUM_NODES -n $SLURM_NTASKS -c $SLURM_CPUS_PER_TASK \
  singularity exec -c \
  -B ${tmp_dir}:/tmp \
  -B ${dir}:$HOME \
  -B ${tmp_dir}:/var \
  ${imagename} \
  Rscript ~/VisHD/10.7.2.spicyR_test.R ${MODE:-detailed}
