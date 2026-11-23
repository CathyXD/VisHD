#!/bin/bash -l
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=20G
#SBATCH --time=0:30:00
#SBATCH --job-name=replot_enrich
#SBATCH --output="slurmout/replot_enrich-%j.out"
#SBATCH --partition=work
#SBATCH --account=pawsey1424

dir="${MYSCRATCH}"
image="docker://swweng/spatial:4.5v6"
module load singularity/4.3.5-slurm
cd ${dir}
imagename=${image##*/}
imagename=${imagename/:/_}.sif
tmp_dir="/tmp/tmp_$USER"
mkdir -p $tmp_dir
srun -N 1 -n 1 -c 1 \
singularity exec -c -B ${tmp_dir}:/tmp -B ${dir}:$HOME -B ${tmp_dir}:/var \
${imagename} Rscript ~/VisHD/replot_enrich_dotplot.R
