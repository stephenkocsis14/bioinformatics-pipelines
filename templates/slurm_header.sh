#!/usr/bin/env bash
#SBATCH --job-name=PIPELINE_STEP
#SBATCH --partition=compute
#SBATCH --account=default
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
# For array jobs, add: #SBATCH --array=1-N
# For dependencies, add: #SBATCH --dependency=afterok:JOB_ID

set -euo pipefail
