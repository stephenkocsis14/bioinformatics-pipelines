#!/usr/bin/env bash
#SBATCH --job-name=bulk_fastqc
set -euo pipefail

# Source config
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"

# Get sample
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
if [ "${SEQ_MODE}" = "PE" ] && [ -n "${FASTQ_R2}" ]; then
    fastqc -t "${SLURM_CPUS_PER_TASK:-${FASTQC_CPUS}}" -o "${OUTDIR}" "${FASTQ_R1}" "${FASTQ_R2}"
else
    fastqc -t "${SLURM_CPUS_PER_TASK:-${FASTQC_CPUS}}" -o "${OUTDIR}" "${FASTQ_R1}"
fi

log_info "FastQC complete for ${SAMPLE_ID}"
