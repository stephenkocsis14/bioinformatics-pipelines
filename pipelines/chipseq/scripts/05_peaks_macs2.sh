#!/usr/bin/env bash
#SBATCH --job-name=chip_macs2
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "MACS2 Peak Calling — ${SAMPLE_ID}"

# Check if this is an IP sample
CONTROL_ID=$(awk -F'\t' -v sid="${SAMPLE_ID}" '$1==sid && $3=="IP" {print $4}' "${SAMPLE_SHEET}")
if [ -z "${CONTROL_ID}" ]; then
    log_info "${SAMPLE_ID} is not an IP sample or has no control, skipping peak calling"
    exit 0
fi

OUTDIR="${OUTPUT_DIR}/05_peaks_macs2/${SAMPLE_ID}"
DEDUP_DIR="${OUTPUT_DIR}/04_dedup"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_MACS2}"

TREATMENT_BAM="${DEDUP_DIR}/${SAMPLE_ID}/${SAMPLE_ID}_dedup.bam"
CONTROL_BAM="${DEDUP_DIR}/${CONTROL_ID}/${CONTROL_ID}_dedup.bam"
check_file_exists "${TREATMENT_BAM}"
check_file_exists "${CONTROL_BAM}"

# Set format
FORMAT="BAMPE"
[ "${SEQ_MODE}" = "SE" ] && FORMAT="BAM"

# Set peak type
PEAK_ARGS=""
if [ "${PEAK_TYPE}" = "broad" ]; then
    PEAK_ARGS="--broad --broad-cutoff ${MACS2_QVALUE}"
fi

macs2 callpeak \
    -t "${TREATMENT_BAM}" \
    -c "${CONTROL_BAM}" \
    -f "${FORMAT}" \
    -g "${MACS2_GENOME_SIZE}" \
    -n "${SAMPLE_ID}" \
    --outdir "${OUTDIR}" \
    -q "${MACS2_QVALUE}" \
    --keep-dup all \
    -B --SPMR \
    ${PEAK_ARGS}

log_info "MACS2 peaks: $(wc -l < "${OUTDIR}/${SAMPLE_ID}_peaks.narrowPeak" 2>/dev/null || wc -l < "${OUTDIR}/${SAMPLE_ID}_peaks.broadPeak" 2>/dev/null || echo 0)"
log_info "MACS2 peak calling complete for ${SAMPLE_ID}"
