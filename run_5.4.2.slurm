#!/bin/bash -l
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=80G
#SBATCH --time=3:00:00
#SBATCH --job-name=archetype_module_expr
#SBATCH --output="slurmout/5.4.2.archetype_module_expression-%j.out"
#SBATCH --mail-user=Sirui.Weng@petermac.org
#SBATCH --mail-type=ALL
#SBATCH --partition=work
#SBATCH --account=pawsey1424

dir="${MYSCRATCH}"
image="docker://swweng/spatial:4.5v6"

module load singularity/4.3.5-slurm

mkdir -p $dir
cd ${dir}

imagename=${image##*/}
imagename=${imagename/:/_}.sif

tmp_dir="/tmp/tmp_$USER"
mkdir -p $tmp_dir

srun -N $SLURM_JOB_NUM_NODES -n $SLURM_NTASKS -c $SLURM_CPUS_PER_TASK \
singularity exec -c \
-B ${tmp_dir}:/tmp \
-B ${dir}:$HOME \
-B ${tmp_dir}:/var \
${imagename} \
Rscript ~/VisHD/5.4.2.archetype_module_expression.R
