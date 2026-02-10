#!/usr/bin/env bash
#SBATCH --job-name=atac_fastqc
set -euo pipefail

# =============================================================================
# 01_fastqc.sh — Quality control of raw ATAC-seq FASTQ files
# Array job: one task per sample
# Usage: sbatch --array=1-N 01_fastqc.sh <sample_list.txt>
# =============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"

# Get sample from SLURM array
SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "FastQC — ${SAMPLE_ID}"

# Setup
OUTDIR="${OUTPUT_DIR}/01_fastqc/${SAMPLE_ID}"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_FASTQC}"

# Detect FASTQs
detect_fastq_files "${FASTQ_DIR}/${SAMPLE_ID}" "${SEQ_MODE}"

# Run FastQC
THREADS="${SLURM_CPUS_PER_TASK:-${FASTQC_CPUS}}"

if [ "${SEQ_MODE}" = "PE" ] && [ -n "${FASTQ_R2}" ]; then
    fastqc -t "${THREADS}" -o "${OUTDIR}" "${FASTQ_R1}" "${FASTQ_R2}"
else
    fastqc -t "${THREADS}" -o "${OUTDIR}" "${FASTQ_R1}"
fi

log_info "FastQC complete for ${SAMPLE_ID}"
