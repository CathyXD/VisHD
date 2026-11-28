#!/bin/bash -l
#SBATCH --ntasks=1 --cpus-per-task=1 --mem=20G --time=0:20:00
#SBATCH --job-name=blisa_probe --output=/scratch/pawsey1172/sweng/VisHD/10.9.test_blisa/scratch_probe/probe-%j.out
#SBATCH --account=pawsey1172 --partition=work
module load singularity/4.3.5-slurm
cd $MYSCRATCH; mkdir -p /tmp/tmp_$USER
singularity exec -c -B /tmp/tmp_$USER:/tmp -B $MYSCRATCH:$HOME -B /tmp/tmp_$USER:/var spatial_4.5v6.sif Rscript ~/VisHD/10.9.test_blisa/scratch_probe/${1:-probe.R}
