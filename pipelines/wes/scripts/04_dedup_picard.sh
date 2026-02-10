#!/usr/bin/env bash
#SBATCH --job-name=wes_dedup
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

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

# Mark duplicates (standard — no exome interval restriction needed)
picard MarkDuplicates \
    I="${INPUT_BAM}" \
    O="${OUTDIR}/${SAMPLE_ID}_dedup.bam" \
    M="${OUTDIR}/${SAMPLE_ID}_dedup_metrics.txt" \
    REMOVE_DUPLICATES=false \
    CREATE_INDEX=true \
    VALIDATION_STRINGENCY=LENIENT \
    TMP_DIR="${OUTDIR}/tmp"

# Generate alignment stats on deduped BAM
samtools flagstat "${OUTDIR}/${SAMPLE_ID}_dedup.bam" > "${OUTDIR}/${SAMPLE_ID}_dedup_flagstat.txt"
samtools idxstats "${OUTDIR}/${SAMPLE_ID}_dedup.bam" > "${OUTDIR}/${SAMPLE_ID}_dedup_idxstats.txt"

# Clean up tmp directory
rm -rf "${OUTDIR}/tmp"

log_info "MarkDuplicates complete for ${SAMPLE_ID}"
