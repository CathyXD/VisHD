#!/bin/bash -l
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=3:00:00
#SBATCH --job-name=spicyR_install
#SBATCH --output="slurmout/10.7.0.install-%j.out"
#SBATCH --account=pawsey1172
#SBATCH --partition=work

# Use bioconductor_docker devel-R-4.6.1 (R 4.6.1, Bioc 3.24); install spicyR into ~/R_Library/4.6.
dir="${MYSCRATCH}"
module load singularity/4.3.5-slurm
cd ${dir}
mkdir -p ${dir}/R_Library/4.6
tmp_dir="/tmp/tmp_$USER"; mkdir -p $tmp_dir

singularity exec -c -B ${tmp_dir}:/tmp -B ${dir}:$HOME bioconductor_docker_devel-R-4.6.1.sif Rscript -e '
  print(R.version.string)
  options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = 8)
  lib <- "~/R_Library/4.6"; .libPaths(c(lib, .libPaths()))
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", lib = lib)
  BiocManager::install(c("spicyR", "dplyr", "tidyr", "ggplot2", "SpatialExperiment"), version = "devel",
                       lib = lib, update = FALSE, ask = FALSE)
  library(spicyR, lib.loc = lib); for (p in c("dplyr","tidyr","ggplot2","SpatialExperiment","spicyR")) {library(p, character.only=TRUE); cat(p, "OK\n")}'
