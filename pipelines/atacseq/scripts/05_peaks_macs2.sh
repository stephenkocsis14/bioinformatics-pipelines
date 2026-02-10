#!/usr/bin/env bash
#SBATCH --job-name=atac_macs2
set -euo pipefail

# =============================================================================
# 05_peaks_macs2.sh — MACS2 peak calling with ATAC-seq specific parameters
# Array job: one task per sample
# - Uses --nomodel --shift -100 --extsize 200 for Tn5 transposase correction
# - No control/input required for ATAC-seq
# - Uses --keep-dup all (duplicates already removed by Picard)
# - Outputs signal tracks with -B --SPMR
# Usage: sbatch --array=1-N 05_peaks_macs2.sh <sample_list.txt>
# =============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "MACS2 Peak Calling (ATAC) — ${SAMPLE_ID}"

OUTDIR="${OUTPUT_DIR}/05_peaks_macs2/${SAMPLE_ID}"
DEDUP_DIR="${OUTPUT_DIR}/04_dedup/${SAMPLE_ID}"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_MACS2}"

INPUT_BAM="${DEDUP_DIR}/${SAMPLE_ID}_dedup.bam"
check_file_exists "${INPUT_BAM}"

FORMAT="BAMPE"
[ "${SEQ_MODE}" = "SE" ] && FORMAT="BAM"

macs2 callpeak \
    -t "${INPUT_BAM}" \
    -f "${FORMAT}" \
    -g "${MACS2_GENOME_SIZE}" \
    -n "${SAMPLE_ID}" \
    --outdir "${OUTDIR}" \
    -q "${MACS2_QVALUE}" \
    --nomodel \
    --shift "${MACS2_SHIFT}" \
    --extsize "${MACS2_EXTSIZE}" \
    --keep-dup all \
    -B --SPMR

log_info "MACS2 peaks: $(wc -l < "${OUTDIR}/${SAMPLE_ID}_peaks.narrowPeak" 2>/dev/null || echo 0)"
log_info "MACS2 ATAC peak calling complete for ${SAMPLE_ID}"
