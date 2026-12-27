#!/bin/bash

#SBATCH --job-name=conf_2014
#SBATCH --clusters=serial
#SBATCH --partition=serial_std
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH --array=1-33%8
#SBATCH --output=Logs/conformal_baseline_%A_%a.log

set -e

module load r/4.5.3-gcc14-mkl

export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

cd "$HOME/rtc_synthetic_control"

echo "Task ID: $SLURM_ARRAY_TASK_ID"
echo "Task started: $(date)"

Rscript Workflow/05_conformal_inference/05_07_conformal_parallel_baseline.R \
    worker "$SLURM_ARRAY_TASK_ID"

echo "Task finished: $(date)"

