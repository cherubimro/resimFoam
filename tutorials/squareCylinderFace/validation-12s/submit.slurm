#!/bin/bash
#
# Copyright (C) 2024-2026 Alin-Adrian Anton <alin.anton@upt.ro>
# Part of resimFoam (GPLv3, see COPYING), built on OpenFOAM.
#
#------------------------------------------------------------------------------
# SLURM batch script for the tier-2 12 s statistical validation.
# EDIT the placeholders (<...>) for your cluster, then:  sbatch submit.slurm
# One winner recipe per submission; change MODE/SIZE and resubmit (or make an
# array over MODE=2,3).  See README.md.
#------------------------------------------------------------------------------
#SBATCH --job-name=resim-12s
#SBATCH --account=<ACCOUNT>
#SBATCH --partition=<PARTITION>
#SBATCH --nodes=1
#SBATCH --ntasks=<NPROCS>            # MPI ranks for the SOURCE run (replay is serial)
#SBATCH --cpus-per-task=1
#SBATCH --time=<HH:MM:SS>            # VERBATIM 12 s is long -- size generously
#SBATCH --output=resim-12s-%j.out

set -euo pipefail

# --- 1. the numerical stack: source the SAME env source + replay must share ---
# Strongly recommended: run inside the Apptainer image so the BLAS/compiler that
# produced the store also does the replay (the strict-0 / PORT-PLAN provenance
# rule), e.g.:
#   apptainer exec --bind "$PWD":/work --pwd /work resimFoam.sif \
#       env MODE=$MODE SIZE=$SIZE NPROCS=$SLURM_NTASKS ./run-validation.sh
# Or a native module/spack build:
# module load openfoam/2606 petsc/3.25.3            # <-- your site's modules
source /EDIT_ME/openfoam2606/etc/bashrc            # <-- EDIT: path to the bashrc
export PETSC_DIR=/EDIT_ME/petsc-3.25.3 PETSC_ARCH= # <-- EDIT: PETSc prefix (empty ARCH = prefix build)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1     # strict-0 baseline

# --- 2. parameters (override on the sbatch line: sbatch --export=MODE=3,... ) ---
export MODE=${MODE:-2}
export SIZE=${SIZE:-VERBATIM}
export NPROCS=${SLURM_NTASKS:-1}
export TEND=${TEND:-12} WIN_START=${WIN_START:-6} WIN_END=${WIN_END:-12}
export NSTRIDE=${NSTRIDE:-50} RSTOL=${RSTOL:-0.05}

# --- 3. run (from this directory) --------------------------------------------
cd "$SLURM_SUBMIT_DIR"
srun --ntasks=1 bash ./run-validation.sh   # run-validation.sh itself calls mpirun -np NPROCS for the source
