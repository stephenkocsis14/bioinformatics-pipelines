#!/usr/bin/env bash
#SBATCH --job-name=chip_annotation
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

log_step "HOMER Peak Annotation"

OUTDIR="${OUTPUT_DIR}/11_annotation"
PEAKS_DIR="${OUTPUT_DIR}/05_peaks_macs2"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_HOMER}"

# Determine peak file extension based on peak type
if [ "${PEAK_TYPE}" = "broad" ]; then
    PEAK_EXT="broadPeak"
else
    PEAK_EXT="narrowPeak"
fi

# Determine HOMER genome string
HOMER_GENOME="hg38"
if [ "${GENOME}" = "mouse" ] || [ "${GENOME}" = "mm39" ]; then
    HOMER_GENOME="mm39"
fi

# Iterate over all IP samples and annotate peaks
IP_SAMPLES=$(awk -F'\t' '$3=="IP" && NR>1 {print $1}' "${SAMPLE_SHEET}")

if [ -z "${IP_SAMPLES}" ]; then
    log_warn "No IP samples found in sample sheet, skipping annotation"
    exit 0
fi

for SAMPLE_ID in ${IP_SAMPLES}; do
    PEAK_FILE="${PEAKS_DIR}/${SAMPLE_ID}/${SAMPLE_ID}_peaks.${PEAK_EXT}"

    if [ ! -f "${PEAK_FILE}" ]; then
        log_warn "Peak file not found for ${SAMPLE_ID}: ${PEAK_FILE}, skipping"
        continue
    fi

    ANNOT_OUT="${OUTDIR}/${SAMPLE_ID}"
    setup_output_dirs "${ANNOT_OUT}"

    log_info "Annotating peaks for ${SAMPLE_ID}"

    # Run annotatePeaks.pl for genomic feature annotation
    annotatePeaks.pl \
        "${PEAK_FILE}" \
        "${HOMER_GENOME}" \
        -gtf "${GENOME_GTF}" \
        -annStats "${ANNOT_OUT}/${SAMPLE_ID}_annotation_stats.txt" \
        -go "${ANNOT_OUT}/gene_ontology" \
        > "${ANNOT_OUT}/${SAMPLE_ID}_annotated_peaks.txt"

    log_info "Peak annotation complete for ${SAMPLE_ID}"

    # Extract annotation summary (feature distribution)
    if [ -f "${ANNOT_OUT}/${SAMPLE_ID}_annotation_stats.txt" ]; then
        log_info "Annotation distribution for ${SAMPLE_ID}:"
        head -20 "${ANNOT_OUT}/${SAMPLE_ID}_annotation_stats.txt"
    fi

    # Generate distance-to-TSS distribution
    annotatePeaks.pl \
        "${PEAK_FILE}" \
        "${HOMER_GENOME}" \
        -size 10000 \
        -hist 100 \
        > "${ANNOT_OUT}/${SAMPLE_ID}_tss_distance_hist.txt"

    log_info "TSS distance histogram generated for ${SAMPLE_ID}"
done

# -------------------------------------------------------------------------
# Merged annotation summary across all samples
# -------------------------------------------------------------------------
log_info "Generating merged annotation summary"

MERGE_DIR="${OUTDIR}/merged"
setup_output_dirs "${MERGE_DIR}"

# Collect all peak files for a combined annotation
ALL_PEAKS=()
for SAMPLE_ID in ${IP_SAMPLES}; do
    PEAK_FILE="${PEAKS_DIR}/${SAMPLE_ID}/${SAMPLE_ID}_peaks.${PEAK_EXT}"
    if [ -f "${PEAK_FILE}" ]; then
        ALL_PEAKS+=("${PEAK_FILE}")
    fi
done

if [ ${#ALL_PEAKS[@]} -gt 0 ]; then
    # Merge all peaks into a combined set
    cat "${ALL_PEAKS[@]}" | sort -k1,1 -k2,2n > "${MERGE_DIR}/all_peaks_combined.bed"

    annotatePeaks.pl \
        "${MERGE_DIR}/all_peaks_combined.bed" \
        "${HOMER_GENOME}" \
        -gtf "${GENOME_GTF}" \
        -annStats "${MERGE_DIR}/merged_annotation_stats.txt" \
        > "${MERGE_DIR}/merged_annotated_peaks.txt"

    log_info "Merged annotation stats:"
    head -20 "${MERGE_DIR}/merged_annotation_stats.txt" 2>/dev/null || true
fi

log_info "HOMER peak annotation complete for all samples"
