#!/usr/bin/env bash
#SBATCH --job-name=wes_exome_qc
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "Exome QC — ${SAMPLE_ID}"

OUTDIR="${OUTPUT_DIR}/14_exome_qc/${SAMPLE_ID}"
BQSR_DIR="${OUTPUT_DIR}/05_bqsr/${SAMPLE_ID}"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_PICARD}"
safe_module_load "${MOD_SAMTOOLS}"

INPUT_BAM="${BQSR_DIR}/${SAMPLE_ID}_recal.bam"
check_file_exists "${INPUT_BAM}"
check_file_exists "${GENOME_FASTA}"
check_file_exists "${EXOME_BAIT_INTERVALS}"
check_file_exists "${EXOME_TARGET_INTERVALS}"

# -------------------------------------------------------------------------
# Convert BED to Picard interval list format
# -------------------------------------------------------------------------
DICT_FILE="${GENOME_FASTA%.fa}.dict"
if [ ! -f "${DICT_FILE}" ]; then
    DICT_FILE="${GENOME_FASTA%.fasta}.dict"
fi
check_file_exists "${DICT_FILE}"

picard BedToIntervalList \
    I="${EXOME_BAIT_INTERVALS}" \
    O="${OUTDIR}/bait_intervals.interval_list" \
    SD="${DICT_FILE}"

picard BedToIntervalList \
    I="${EXOME_TARGET_INTERVALS}" \
    O="${OUTDIR}/target_intervals.interval_list" \
    SD="${DICT_FILE}"

# -------------------------------------------------------------------------
# CollectHsMetrics — primary exome QC metric collection
# Generates: on-target rate, mean target coverage, fold enrichment,
#            coverage uniformity, PCT_TARGET_BASES_XN, etc.
# -------------------------------------------------------------------------
picard CollectHsMetrics \
    I="${INPUT_BAM}" \
    O="${OUTDIR}/${SAMPLE_ID}_hs_metrics.txt" \
    R="${GENOME_FASTA}" \
    BAIT_INTERVALS="${OUTDIR}/bait_intervals.interval_list" \
    TARGET_INTERVALS="${OUTDIR}/target_intervals.interval_list" \
    PER_TARGET_COVERAGE="${OUTDIR}/${SAMPLE_ID}_per_target_coverage.txt" \
    PER_BASE_COVERAGE="${OUTDIR}/${SAMPLE_ID}_per_base_coverage.txt" \
    COVERAGE_CAP="${EXOME_COVERAGE_CAP}" \
    VALIDATION_STRINGENCY=LENIENT

# -------------------------------------------------------------------------
# CollectInsertSizeMetrics
# -------------------------------------------------------------------------
picard CollectInsertSizeMetrics \
    I="${INPUT_BAM}" \
    O="${OUTDIR}/${SAMPLE_ID}_insert_size_metrics.txt" \
    H="${OUTDIR}/${SAMPLE_ID}_insert_size_histogram.pdf" \
    VALIDATION_STRINGENCY=LENIENT || \
    log_warn "CollectInsertSizeMetrics failed (non-fatal — may require paired-end data)"

# -------------------------------------------------------------------------
# CollectAlignmentSummaryMetrics
# -------------------------------------------------------------------------
picard CollectAlignmentSummaryMetrics \
    I="${INPUT_BAM}" \
    O="${OUTDIR}/${SAMPLE_ID}_alignment_summary_metrics.txt" \
    R="${GENOME_FASTA}" \
    VALIDATION_STRINGENCY=LENIENT

# -------------------------------------------------------------------------
# Depth of coverage summary using samtools
# -------------------------------------------------------------------------
samtools depth -b "${INTERVALS_BED}" "${INPUT_BAM}" | \
    awk '{sum+=$3; n++} END {print "Mean depth:", sum/n; print "Bases covered:", n}' > \
    "${OUTDIR}/${SAMPLE_ID}_depth_summary.txt"

# -------------------------------------------------------------------------
# Coverage at key thresholds
# -------------------------------------------------------------------------
samtools depth -b "${INTERVALS_BED}" "${INPUT_BAM}" | \
    awk '
    BEGIN { total=0; ge1=0; ge10=0; ge20=0; ge30=0; ge50=0; ge100=0 }
    {
        total++
        if ($3 >= 1) ge1++
        if ($3 >= 10) ge10++
        if ($3 >= 20) ge20++
        if ($3 >= 30) ge30++
        if ($3 >= 50) ge50++
        if ($3 >= 100) ge100++
    }
    END {
        printf "Total target bases: %d\n", total
        printf "Bases >= 1x:   %d (%.2f%%)\n", ge1, (ge1/total)*100
        printf "Bases >= 10x:  %d (%.2f%%)\n", ge10, (ge10/total)*100
        printf "Bases >= 20x:  %d (%.2f%%)\n", ge20, (ge20/total)*100
        printf "Bases >= 30x:  %d (%.2f%%)\n", ge30, (ge30/total)*100
        printf "Bases >= 50x:  %d (%.2f%%)\n", ge50, (ge50/total)*100
        printf "Bases >= 100x: %d (%.2f%%)\n", ge100, (ge100/total)*100
    }
    ' > "${OUTDIR}/${SAMPLE_ID}_coverage_thresholds.txt"

log_info "Exome QC complete for ${SAMPLE_ID}"
