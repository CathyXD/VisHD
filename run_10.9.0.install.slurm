#!/bin/bash -l
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=1:00:00
#SBATCH --job-name=blisa_install
#SBATCH --output="slurmout/10.9.0.install-%j.out"
#SBATCH --account=pawsey1172
#SBATCH --partition=work

# Install blisa (GitHub 1.0.2; CRAN is 1.0.0) + missing deps into ~/R_Library/4.5 for the spatial:4.5v6 image.
dir="${MYSCRATCH}"
module load singularity/4.3.5-slurm
cd ${dir}
tmp_dir="/tmp/tmp_$USER"; mkdir -p $tmp_dir

singularity exec -c -B ${tmp_dir}:/tmp -B ${dir}:$HOME -B ${tmp_dir}:/var spatial_4.5v6.sif Rscript -e '
  print(R.version.string)
  options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = 8)
  lib <- "~/R_Library/4.5"; .libPaths(c(lib, .libPaths()))
  print(.libPaths())
  # container has no cmake; s2 needs it to build its vendored Abseil (official binary in $MYSCRATCH/bin)
  Sys.setenv(PATH = paste(path.expand("~/bin/cmake-3.31.6-linux-x86_64/bin"), Sys.getenv("PATH"), sep = ":"))
  system("cmake --version")
  # ~/R_Library/4.5 copies of these were gutted by the scratch purge (no NAMESPACE / R/) and
  # shadow the container versions -> reinstall the sf/spdep chain over them
  install.packages(c("wk", "s2", "units", "proxy", "e1071", "classInt", "sf", "spData", "spdep"), lib = lib)
  for (p in c("rlang", "sf", "spdep")) { library(p, character.only = TRUE); cat(p, as.character(packageVersion(p)), "OK\n") }
  if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes", lib = lib)
  remotes::install_github("ChenLaboratory/blisa", lib = lib, dependencies = TRUE, upgrade = "never", force = TRUE)
  library(blisa, lib.loc = lib); cat("blisa", as.character(packageVersion("blisa", lib.loc = lib)), "OK\n")'
