#!/usr/bin/env bash
#SBATCH --job-name=wgs_bqsr
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "GATK BQSR — ${SAMPLE_ID}"

OUTDIR="${OUTPUT_DIR}/05_bqsr/${SAMPLE_ID}"
DEDUP_DIR="${OUTPUT_DIR}/04_dedup/${SAMPLE_ID}"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_GATK}"
safe_module_load "${MOD_SAMTOOLS}"

INPUT_BAM="${DEDUP_DIR}/${SAMPLE_ID}_dedup.bam"
check_file_exists "${INPUT_BAM}"

# Build known sites arguments
KNOWN_SITES_ARGS="--known-sites ${DBSNP}"
if [ -n "${KNOWN_INDELS:-}" ]; then
    KNOWN_SITES_ARGS="${KNOWN_SITES_ARGS} --known-sites ${KNOWN_INDELS}"
fi

# BaseRecalibrator
log_info "Running BaseRecalibrator for ${SAMPLE_ID}"
gatk BaseRecalibrator \
    -I "${INPUT_BAM}" \
    -R "${GENOME_FASTA}" \
    ${KNOWN_SITES_ARGS} \
    -O "${OUTDIR}/${SAMPLE_ID}_recal_data.table"

# ApplyBQSR
log_info "Running ApplyBQSR for ${SAMPLE_ID}"
gatk ApplyBQSR \
    -I "${INPUT_BAM}" \
    -R "${GENOME_FASTA}" \
    --bqsr-recal-file "${OUTDIR}/${SAMPLE_ID}_recal_data.table" \
    -O "${OUTDIR}/${SAMPLE_ID}_recal.bam"

samtools index "${OUTDIR}/${SAMPLE_ID}_recal.bam"

log_info "BQSR complete for ${SAMPLE_ID}"
