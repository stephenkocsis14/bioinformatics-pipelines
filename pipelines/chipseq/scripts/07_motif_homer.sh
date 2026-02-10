#!/usr/bin/env bash
#SBATCH --job-name=chip_motif_homer
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

log_step "HOMER Motif Analysis"

OUTDIR="${OUTPUT_DIR}/07_motif_homer"
PEAKS_DIR="${OUTPUT_DIR}/05_peaks_macs2"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_HOMER}"

THREADS="${SLURM_CPUS_PER_TASK:-${MOTIF_CPUS}}"

# Determine peak file extension based on peak type
if [ "${PEAK_TYPE}" = "broad" ]; then
    PEAK_EXT="broadPeak"
else
    PEAK_EXT="narrowPeak"
fi

# Iterate over all IP samples and run motif finding on each
IP_SAMPLES=$(awk -F'\t' '$3=="IP" && NR>1 {print $1}' "${SAMPLE_SHEET}")

if [ -z "${IP_SAMPLES}" ]; then
    log_warn "No IP samples found in sample sheet, skipping motif analysis"
    exit 0
fi

for SAMPLE_ID in ${IP_SAMPLES}; do
    PEAK_FILE="${PEAKS_DIR}/${SAMPLE_ID}/${SAMPLE_ID}_peaks.${PEAK_EXT}"

    if [ ! -f "${PEAK_FILE}" ]; then
        log_warn "Peak file not found for ${SAMPLE_ID}: ${PEAK_FILE}, skipping"
        continue
    fi

    MOTIF_OUTDIR="${OUTDIR}/${SAMPLE_ID}"
    setup_output_dirs "${MOTIF_OUTDIR}"

    log_info "Running HOMER findMotifsGenome for ${SAMPLE_ID}"

    # Determine genome build string for HOMER
    HOMER_GENOME="hg38"
    if [ "${GENOME}" = "mouse" ] || [ "${GENOME}" = "mm39" ]; then
        HOMER_GENOME="mm39"
    fi

    findMotifsGenome.pl \
        "${PEAK_FILE}" \
        "${HOMER_GENOME}" \
        "${MOTIF_OUTDIR}" \
        -size 200 \
        -p "${THREADS}" \
        -preparsedDir "${OUTDIR}/preparsed"

    log_info "HOMER motif analysis complete for ${SAMPLE_ID}"
done

log_info "HOMER motif analysis complete for all samples"
