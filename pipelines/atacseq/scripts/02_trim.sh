#!/usr/bin/env bash
#SBATCH --job-name=atac_trim
set -euo pipefail

# =============================================================================
# 02_trim.sh — Adapter trimming with Trimmomatic (Nextera adapters for ATAC-seq)
# Array job: one task per sample
# Usage: sbatch --array=1-N 02_trim.sh <sample_list.txt>
# =============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"

# Get sample from SLURM array
SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "Trimmomatic (Nextera) — ${SAMPLE_ID}"

# Setup
OUTDIR="${OUTPUT_DIR}/02_trimmed/${SAMPLE_ID}"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_TRIMMOMATIC}"

# Detect FASTQs
detect_fastq_files "${FASTQ_DIR}/${SAMPLE_ID}" "${SEQ_MODE}"

THREADS="${SLURM_CPUS_PER_TASK:-${TRIM_CPUS}}"

if [ "${SEQ_MODE}" = "PE" ] && [ -n "${FASTQ_R2}" ]; then
    trimmomatic PE -threads "${THREADS}" \
        "${FASTQ_R1}" "${FASTQ_R2}" \
        "${OUTDIR}/${SAMPLE_ID}_R1_trimmed.fastq.gz" "${OUTDIR}/${SAMPLE_ID}_R1_unpaired.fastq.gz" \
        "${OUTDIR}/${SAMPLE_ID}_R2_trimmed.fastq.gz" "${OUTDIR}/${SAMPLE_ID}_R2_unpaired.fastq.gz" \
        ILLUMINACLIP:"${TRIM_ADAPTERS}":2:30:10:2:True \
        LEADING:"${TRIM_LEADING}" \
        TRAILING:"${TRIM_TRAILING}" \
        SLIDINGWINDOW:"${TRIM_SLIDINGWINDOW}" \
        MINLEN:"${TRIM_MINLEN}" \
        2>&1 | tee "${OUTDIR}/${SAMPLE_ID}_trimmomatic.log"
else
    trimmomatic SE -threads "${THREADS}" \
        "${FASTQ_R1}" \
        "${OUTDIR}/${SAMPLE_ID}_trimmed.fastq.gz" \
        ILLUMINACLIP:"${TRIM_ADAPTERS}":2:30:10 \
        LEADING:"${TRIM_LEADING}" \
        TRAILING:"${TRIM_TRAILING}" \
        SLIDINGWINDOW:"${TRIM_SLIDINGWINDOW}" \
        MINLEN:"${TRIM_MINLEN}" \
        2>&1 | tee "${OUTDIR}/${SAMPLE_ID}_trimmomatic.log"
fi

log_info "Trimmomatic complete for ${SAMPLE_ID}"
