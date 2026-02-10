#!/usr/bin/env bash
#SBATCH --job-name=atac_fragsize
set -euo pipefail

# =============================================================================
# 08_fragment_size.sh — Fragment size distribution analysis
# Array job: one task per sample
# Uses Picard CollectInsertSizeMetrics to generate insert size histograms
# ATAC-seq should show nucleosomal periodicity (~200bp peaks)
# Usage: sbatch --array=1-N 08_fragment_size.sh <sample_list.txt>
# =============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "Fragment Size Distribution — ${SAMPLE_ID}"

OUTDIR="${OUTPUT_DIR}/08_fragment_size/${SAMPLE_ID}"
DEDUP_DIR="${OUTPUT_DIR}/04_dedup/${SAMPLE_ID}"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_PICARD}"

INPUT_BAM="${DEDUP_DIR}/${SAMPLE_ID}_dedup.bam"
check_file_exists "${INPUT_BAM}"

if [ "${SEQ_MODE}" != "PE" ]; then
    log_warn "Fragment size analysis requires paired-end data. Skipping ${SAMPLE_ID}."
    exit 0
fi

# ---------------------------------------------------------------------------
# Picard CollectInsertSizeMetrics
# ---------------------------------------------------------------------------
picard CollectInsertSizeMetrics \
    INPUT="${INPUT_BAM}" \
    OUTPUT="${OUTDIR}/${SAMPLE_ID}_insert_size_metrics.txt" \
    HISTOGRAM_FILE="${OUTDIR}/${SAMPLE_ID}_insert_size_histogram.pdf" \
    METRIC_ACCUMULATION_LEVEL=ALL_READS \
    INCLUDE_DUPLICATES=false \
    VALIDATION_STRINGENCY=LENIENT

# ---------------------------------------------------------------------------
# Extract summary statistics
# ---------------------------------------------------------------------------
MEDIAN_SIZE=$(grep -A 1 "^MEDIAN_INSERT_SIZE" "${OUTDIR}/${SAMPLE_ID}_insert_size_metrics.txt" | tail -1 | cut -f1)
MEAN_SIZE=$(grep -A 1 "^MEDIAN_INSERT_SIZE" "${OUTDIR}/${SAMPLE_ID}_insert_size_metrics.txt" | tail -1 | cut -f6)
STDEV=$(grep -A 1 "^MEDIAN_INSERT_SIZE" "${OUTDIR}/${SAMPLE_ID}_insert_size_metrics.txt" | tail -1 | cut -f7)

{
    echo -e "sample_id\tmedian_insert_size\tmean_insert_size\tstd_deviation"
    echo -e "${SAMPLE_ID}\t${MEDIAN_SIZE:-NA}\t${MEAN_SIZE:-NA}\t${STDEV:-NA}"
} > "${OUTDIR}/${SAMPLE_ID}_fragment_summary.tsv"

log_info "Median insert size: ${MEDIAN_SIZE:-NA} bp"
log_info "Mean insert size: ${MEAN_SIZE:-NA} bp"

# ---------------------------------------------------------------------------
# Extract raw histogram data for custom plotting
# ---------------------------------------------------------------------------
# The histogram section starts after a blank line following "## HISTOGRAM"
awk '/^## HISTOGRAM/{found=1; next} found && /^$/{exit} found{print}' \
    "${OUTDIR}/${SAMPLE_ID}_insert_size_metrics.txt" \
    > "${OUTDIR}/${SAMPLE_ID}_insert_size_histogram_data.tsv"

log_info "Fragment size distribution analysis complete for ${SAMPLE_ID}"
