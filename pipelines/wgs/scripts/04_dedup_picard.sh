#!/usr/bin/env bash
#SBATCH --job-name=wgs_dedup
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "Picard MarkDuplicates — ${SAMPLE_ID}"

OUTDIR="${OUTPUT_DIR}/04_dedup/${SAMPLE_ID}"
ALIGN_DIR="${OUTPUT_DIR}/03_aligned/${SAMPLE_ID}"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_PICARD}"
safe_module_load "${MOD_SAMTOOLS}"

INPUT_BAM="${ALIGN_DIR}/${SAMPLE_ID}_sorted.bam"
check_file_exists "${INPUT_BAM}"

picard MarkDuplicates \
    INPUT="${INPUT_BAM}" \
    OUTPUT="${OUTDIR}/${SAMPLE_ID}_dedup.bam" \
    METRICS_FILE="${OUTDIR}/${SAMPLE_ID}_dedup_metrics.txt" \
    REMOVE_DUPLICATES=false \
    ASSUME_SORTED=true \
    VALIDATION_STRINGENCY=LENIENT \
    CREATE_INDEX=false

samtools index "${OUTDIR}/${SAMPLE_ID}_dedup.bam"
samtools flagstat "${OUTDIR}/${SAMPLE_ID}_dedup.bam" > "${OUTDIR}/${SAMPLE_ID}_dedup_flagstat.txt"

log_info "Deduplication complete for ${SAMPLE_ID}"
