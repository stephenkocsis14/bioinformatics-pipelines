#!/usr/bin/env bash
#SBATCH --job-name=atac_homer
set -euo pipefail

# =============================================================================
# 12_homer_annotation.sh — Genomic feature annotation of peaks using HOMER
# Single job: processes all sample peak files
# Runs HOMER annotatePeaks.pl on each sample's narrowPeak file and on the
# merged peak set. Outputs feature distribution (promoter, intron, exon, etc.).
# Usage: sbatch 12_homer_annotation.sh <sample_list.txt>
# =============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
log_step "HOMER Peak Annotation — All Samples"

OUTDIR="${OUTPUT_DIR}/12_homer_annotation"
setup_output_dirs "${OUTDIR}" "${OUTDIR}/per_sample" "${OUTDIR}/summary"
safe_module_load "${MOD_HOMER}"

# Determine genome string for HOMER
HOMER_GENOME=""
case "${GENOME}" in
    human|Human|HUMAN|hg38|GRCh38) HOMER_GENOME="hg38" ;;
    mouse|Mouse|MOUSE|mm39|GRCm39) HOMER_GENOME="mm39" ;;
    *) log_error "Unsupported genome for HOMER: ${GENOME}"; exit 1 ;;
esac

# ---------------------------------------------------------------------------
# Annotate each sample's peaks
# ---------------------------------------------------------------------------
while IFS= read -r SAMPLE_ID; do
    PEAK_FILE="${OUTPUT_DIR}/05_peaks_macs2/${SAMPLE_ID}/${SAMPLE_ID}_peaks.narrowPeak"

    if [ ! -f "${PEAK_FILE}" ]; then
        log_warn "Peak file not found for ${SAMPLE_ID}: ${PEAK_FILE}. Skipping."
        continue
    fi

    log_info "Annotating peaks for ${SAMPLE_ID}..."

    # HOMER annotatePeaks
    annotatePeaks.pl \
        "${PEAK_FILE}" \
        "${HOMER_GENOME}" \
        -gtf "${GENOME_GTF}" \
        > "${OUTDIR}/per_sample/${SAMPLE_ID}_annotated.txt" \
        2> "${OUTDIR}/per_sample/${SAMPLE_ID}_annotation.log"

    # Extract feature distribution summary
    annotatePeaks.pl \
        "${PEAK_FILE}" \
        "${HOMER_GENOME}" \
        -gtf "${GENOME_GTF}" \
        -annStats "${OUTDIR}/per_sample/${SAMPLE_ID}_ann_stats.txt" \
        > /dev/null 2>&1 || true

    PEAK_COUNT=$(wc -l < "${PEAK_FILE}")
    log_info "${SAMPLE_ID}: ${PEAK_COUNT} peaks annotated"

done < "${SAMPLE_LIST}"

# ---------------------------------------------------------------------------
# Annotate merged/union peak set (if available from deepTools step)
# ---------------------------------------------------------------------------
MERGED_PEAKS="${OUTPUT_DIR}/10_deeptools/merged_peaks_union.bed"
if [ -f "${MERGED_PEAKS}" ]; then
    log_info "Annotating merged union peak set..."
    annotatePeaks.pl \
        "${MERGED_PEAKS}" \
        "${HOMER_GENOME}" \
        -gtf "${GENOME_GTF}" \
        > "${OUTDIR}/summary/merged_peaks_annotated.txt" \
        2> "${OUTDIR}/summary/merged_peaks_annotation.log"

    annotatePeaks.pl \
        "${MERGED_PEAKS}" \
        "${HOMER_GENOME}" \
        -gtf "${GENOME_GTF}" \
        -annStats "${OUTDIR}/summary/merged_peaks_ann_stats.txt" \
        > /dev/null 2>&1 || true

    log_info "Merged peaks annotated: $(wc -l < "${MERGED_PEAKS}") regions"
fi

# ---------------------------------------------------------------------------
# Annotate DiffBind significant regions (if available)
# ---------------------------------------------------------------------------
DIFFBIND_SIG="${OUTPUT_DIR}/11_diffbind/diffbind_results_significant.tsv"
if [ -f "${DIFFBIND_SIG}" ]; then
    log_info "Annotating DiffBind significant regions..."

    # Convert DiffBind results to BED format
    DIFFBIND_BED="${OUTDIR}/summary/diffbind_significant.bed"
    awk -F'\t' 'NR>1 {print $1"\t"$2"\t"$3"\tregion_"NR"\t"$9"\t."}' "${DIFFBIND_SIG}" > "${DIFFBIND_BED}"

    if [ -s "${DIFFBIND_BED}" ]; then
        annotatePeaks.pl \
            "${DIFFBIND_BED}" \
            "${HOMER_GENOME}" \
            -gtf "${GENOME_GTF}" \
            > "${OUTDIR}/summary/diffbind_significant_annotated.txt" \
            2> "${OUTDIR}/summary/diffbind_significant_annotation.log"

        annotatePeaks.pl \
            "${DIFFBIND_BED}" \
            "${HOMER_GENOME}" \
            -gtf "${GENOME_GTF}" \
            -annStats "${OUTDIR}/summary/diffbind_significant_ann_stats.txt" \
            > /dev/null 2>&1 || true

        log_info "DiffBind significant regions annotated: $(wc -l < "${DIFFBIND_BED}")"
    fi
fi

# ---------------------------------------------------------------------------
# Generate cross-sample summary table
# ---------------------------------------------------------------------------
{
    echo -e "sample_id\ttotal_peaks\tpromoter_tss\texon\tintron\tintergenic"
    while IFS= read -r SAMPLE_ID; do
        ANN_FILE="${OUTDIR}/per_sample/${SAMPLE_ID}_annotated.txt"
        if [ ! -f "${ANN_FILE}" ]; then
            continue
        fi
        TOTAL=$(tail -n +2 "${ANN_FILE}" | wc -l)
        PROMOTER=$(tail -n +2 "${ANN_FILE}" | awk -F'\t' '$8 ~ /promoter-TSS/' | wc -l)
        EXON=$(tail -n +2 "${ANN_FILE}" | awk -F'\t' '$8 ~ /exon/' | wc -l)
        INTRON=$(tail -n +2 "${ANN_FILE}" | awk -F'\t' '$8 ~ /intron/' | wc -l)
        INTERGENIC=$(tail -n +2 "${ANN_FILE}" | awk -F'\t' '$8 ~ /Intergenic/' | wc -l)
        echo -e "${SAMPLE_ID}\t${TOTAL}\t${PROMOTER}\t${EXON}\t${INTRON}\t${INTERGENIC}"
    done < "${SAMPLE_LIST}"
} > "${OUTDIR}/summary/annotation_summary.tsv"

log_info "HOMER annotation complete for all samples"
log_info "Summary: ${OUTDIR}/summary/annotation_summary.tsv"
