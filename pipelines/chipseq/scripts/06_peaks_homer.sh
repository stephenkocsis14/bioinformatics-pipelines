#!/usr/bin/env bash
#SBATCH --job-name=chip_homer_peaks
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "HOMER findPeaks — ${SAMPLE_ID}"

# Check if this is an IP sample
CONTROL_ID=$(awk -F'\t' -v sid="${SAMPLE_ID}" '$1==sid && $3=="IP" {print $4}' "${SAMPLE_SHEET}")
if [ -z "${CONTROL_ID}" ]; then
    log_info "${SAMPLE_ID} is not an IP sample or has no control, skipping HOMER peak calling"
    exit 0
fi

OUTDIR="${OUTPUT_DIR}/06_peaks_homer/${SAMPLE_ID}"
DEDUP_DIR="${OUTPUT_DIR}/04_dedup"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_HOMER}"
safe_module_load "${MOD_SAMTOOLS}"

TREATMENT_BAM="${DEDUP_DIR}/${SAMPLE_ID}/${SAMPLE_ID}_dedup.bam"
CONTROL_BAM="${DEDUP_DIR}/${CONTROL_ID}/${CONTROL_ID}_dedup.bam"
check_file_exists "${TREATMENT_BAM}"
check_file_exists "${CONTROL_BAM}"

# Create tag directories
TREATMENT_TAG="${OUTDIR}/tag_${SAMPLE_ID}"
CONTROL_TAG="${OUTDIR}/tag_${CONTROL_ID}"

log_info "Creating tag directory for treatment: ${SAMPLE_ID}"
makeTagDirectory "${TREATMENT_TAG}" "${TREATMENT_BAM}"

log_info "Creating tag directory for control: ${CONTROL_ID}"
makeTagDirectory "${CONTROL_TAG}" "${CONTROL_BAM}"

# Determine HOMER peak calling style
STYLE_ARGS="-style ${HOMER_STYLE}"

# findPeaks
log_info "Running HOMER findPeaks with style=${HOMER_STYLE}"
findPeaks "${TREATMENT_TAG}" \
    -i "${CONTROL_TAG}" \
    ${STYLE_ARGS} \
    -o "${OUTDIR}/${SAMPLE_ID}_homer_peaks.txt"

# Convert HOMER peak file to BED format for downstream compatibility
pos2bed.pl "${OUTDIR}/${SAMPLE_ID}_homer_peaks.txt" > "${OUTDIR}/${SAMPLE_ID}_homer_peaks.bed"

PEAK_COUNT=$(grep -c "^[^#]" "${OUTDIR}/${SAMPLE_ID}_homer_peaks.txt" 2>/dev/null || echo 0)
log_info "HOMER peaks found: ${PEAK_COUNT}"
log_info "HOMER peak calling complete for ${SAMPLE_ID}"
