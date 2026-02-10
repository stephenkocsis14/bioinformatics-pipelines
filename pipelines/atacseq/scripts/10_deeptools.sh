#!/usr/bin/env bash
#SBATCH --job-name=atac_deeptools
set -euo pipefail

# =============================================================================
# 10_deeptools.sh — deepTools signal analysis and visualization
# Single job: processes all samples
# Steps:
#   1. bamCoverage: generate normalized bigWig files per sample
#   2. computeMatrix at peak regions: heatmap + profile
#   3. plotFingerprint: library complexity assessment
#   4. multiBamSummary + plotCorrelation: sample-level correlation
#   5. plotPCA: dimensionality reduction of samples
# Usage: sbatch 10_deeptools.sh <sample_list.txt>
# =============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
log_step "deepTools Analysis — All Samples"

OUTDIR="${OUTPUT_DIR}/10_deeptools"
setup_output_dirs "${OUTDIR}" "${OUTDIR}/bigwig" "${OUTDIR}/heatmaps" "${OUTDIR}/fingerprint" "${OUTDIR}/correlation"
safe_module_load "${MOD_DEEPTOOLS}"
safe_module_load "${MOD_SAMTOOLS}"

THREADS="${SLURM_CPUS_PER_TASK:-${DEEPTOOLS_CPUS}}"

# ---------------------------------------------------------------------------
# 1. bamCoverage — generate normalized bigWig per sample
# ---------------------------------------------------------------------------
log_info "Generating bigWig files..."

BIGWIG_FILES=()
BAM_FILES=()
SAMPLE_LABELS=()

while IFS= read -r SAMPLE_ID; do
    INPUT_BAM="${OUTPUT_DIR}/04_dedup/${SAMPLE_ID}/${SAMPLE_ID}_dedup.bam"
    if [ ! -f "${INPUT_BAM}" ]; then
        log_warn "BAM not found for ${SAMPLE_ID}: ${INPUT_BAM}. Skipping."
        continue
    fi

    BIGWIG="${OUTDIR}/bigwig/${SAMPLE_ID}.bw"

    bamCoverage \
        -b "${INPUT_BAM}" \
        -o "${BIGWIG}" \
        --binSize "${DEEPTOOLS_BIN_SIZE}" \
        --normalizeUsing "${DEEPTOOLS_NORMALIZE}" \
        -p "${THREADS}" \
        --extendReads

    BIGWIG_FILES+=("${BIGWIG}")
    BAM_FILES+=("${INPUT_BAM}")
    SAMPLE_LABELS+=("${SAMPLE_ID}")

    log_info "bigWig generated: ${BIGWIG}"
done < "${SAMPLE_LIST}"

if [ ${#BIGWIG_FILES[@]} -eq 0 ]; then
    log_error "No bigWig files generated. Exiting."
    exit 1
fi

# ---------------------------------------------------------------------------
# 2. Merge peak files for cross-sample analysis
# ---------------------------------------------------------------------------
log_info "Merging peak files for heatmap..."

MERGED_PEAKS="${OUTDIR}/merged_peaks.bed"
> "${MERGED_PEAKS}"

while IFS= read -r SAMPLE_ID; do
    PEAK_FILE="${OUTPUT_DIR}/05_peaks_macs2/${SAMPLE_ID}/${SAMPLE_ID}_peaks.narrowPeak"
    if [ -f "${PEAK_FILE}" ]; then
        cat "${PEAK_FILE}" >> "${MERGED_PEAKS}"
    fi
done < "${SAMPLE_LIST}"

# Sort and merge overlapping peaks
sort -k1,1 -k2,2n "${MERGED_PEAKS}" | \
    safe_module_load "${MOD_BEDTOOLS}" 2>/dev/null; \
    bedtools merge -i - > "${OUTDIR}/merged_peaks_union.bed"

log_info "Merged peaks: $(wc -l < "${OUTDIR}/merged_peaks_union.bed") regions"

# ---------------------------------------------------------------------------
# 3. computeMatrix + plotHeatmap + plotProfile at peaks
# ---------------------------------------------------------------------------
log_info "Computing signal matrix at peak regions..."

MATRIX="${OUTDIR}/heatmaps/peaks_matrix.gz"

computeMatrix reference-point \
    -S "${BIGWIG_FILES[@]}" \
    -R "${OUTDIR}/merged_peaks_union.bed" \
    --referencePoint center \
    --beforeRegionStartLength "${DEEPTOOLS_BEFORE_START}" \
    --afterRegionStartLength "${DEEPTOOLS_AFTER_END}" \
    --binSize "${DEEPTOOLS_BIN_SIZE}" \
    --missingDataAsZero \
    -p "${THREADS}" \
    --samplesLabel "${SAMPLE_LABELS[@]}" \
    -o "${MATRIX}"

plotHeatmap \
    -m "${MATRIX}" \
    --outFileName "${OUTDIR}/heatmaps/peaks_heatmap.pdf" \
    --colorMap "RdYlBu_r" \
    --refPointLabel "Peak Center" \
    --samplesLabel "${SAMPLE_LABELS[@]}" \
    --whatToShow "heatmap and colorbar" \
    --sortRegions descend \
    --sortUsing mean

plotProfile \
    -m "${MATRIX}" \
    --outFileName "${OUTDIR}/heatmaps/peaks_profile.pdf" \
    --outFileNameData "${OUTDIR}/heatmaps/peaks_profile_data.tab" \
    --refPointLabel "Peak Center" \
    --samplesLabel "${SAMPLE_LABELS[@]}" \
    --perGroup

log_info "Heatmap and profile generated"

# ---------------------------------------------------------------------------
# 4. plotFingerprint — library complexity
# ---------------------------------------------------------------------------
log_info "Running plotFingerprint..."

plotFingerprint \
    -b "${BAM_FILES[@]}" \
    --labels "${SAMPLE_LABELS[@]}" \
    --plotFile "${OUTDIR}/fingerprint/fingerprint.pdf" \
    --outRawCounts "${OUTDIR}/fingerprint/fingerprint_counts.tab" \
    --outQualityMetrics "${OUTDIR}/fingerprint/fingerprint_metrics.tab" \
    -p "${THREADS}" \
    --extendReads

log_info "Fingerprint plot generated"

# ---------------------------------------------------------------------------
# 5. multiBamSummary + plotCorrelation + plotPCA
# ---------------------------------------------------------------------------
log_info "Computing sample correlation..."

multiBamSummary bins \
    --bamfiles "${BAM_FILES[@]}" \
    --labels "${SAMPLE_LABELS[@]}" \
    --binSize 10000 \
    -p "${THREADS}" \
    -o "${OUTDIR}/correlation/multiBamSummary.npz"

plotCorrelation \
    -in "${OUTDIR}/correlation/multiBamSummary.npz" \
    --corMethod spearman \
    --skipZeros \
    --whatToPlot heatmap \
    --plotFile "${OUTDIR}/correlation/spearman_heatmap.pdf" \
    --outFileCorMatrix "${OUTDIR}/correlation/spearman_matrix.tab" \
    --colorMap "RdYlBu_r" \
    --plotNumbers

plotPCA \
    -in "${OUTDIR}/correlation/multiBamSummary.npz" \
    --plotFile "${OUTDIR}/correlation/pca_plot.pdf" \
    --outFileNameData "${OUTDIR}/correlation/pca_data.tab" \
    --labels "${SAMPLE_LABELS[@]}"

log_info "Correlation and PCA plots generated"
log_info "deepTools analysis complete for all samples"
