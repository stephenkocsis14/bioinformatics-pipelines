#!/usr/bin/env bash
#SBATCH --job-name=atac_dedup
set -euo pipefail

# =============================================================================
# 04_dedup_picard.sh — PCR duplicate removal with Picard MarkDuplicates
# Array job: one task per sample
# Usage: sbatch --array=1-N 04_dedup_picard.sh <sample_list.txt>
# =============================================================================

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

THREADS="${SLURM_CPUS_PER_TASK:-${DEDUP_CPUS}}"

# Run Picard MarkDuplicates
picard MarkDuplicates \
    INPUT="${INPUT_BAM}" \
    OUTPUT="${OUTDIR}/${SAMPLE_ID}_dedup.bam" \
    METRICS_FILE="${OUTDIR}/${SAMPLE_ID}_dup_metrics.txt" \
    REMOVE_DUPLICATES=true \
    VALIDATION_STRINGENCY=LENIENT \
    CREATE_INDEX=false \
    TAGGING_POLICY=All

# Index the deduplicated BAM
samtools index -@ "${THREADS}" "${OUTDIR}/${SAMPLE_ID}_dedup.bam"

# Generate post-dedup stats
samtools flagstat "${OUTDIR}/${SAMPLE_ID}_dedup.bam" > "${OUTDIR}/${SAMPLE_ID}_dedup_flagstat.txt"
samtools idxstats "${OUTDIR}/${SAMPLE_ID}_dedup.bam" > "${OUTDIR}/${SAMPLE_ID}_dedup_idxstats.txt"

# Log dedup summary
DUP_PCT=$(grep -A 1 "^LIBRARY" "${OUTDIR}/${SAMPLE_ID}_dup_metrics.txt" | tail -1 | cut -f9)
log_info "Duplication rate: ${DUP_PCT:-N/A}"
log_info "Picard MarkDuplicates complete for ${SAMPLE_ID}"
