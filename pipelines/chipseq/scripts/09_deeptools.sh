#!/usr/bin/env bash
#SBATCH --job-name=chip_deeptools
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

log_step "deepTools Signal Visualization"

# -------------------------------------------------------------------------
# Helper: get effective genome size for normalization
# -------------------------------------------------------------------------
get_effective_genome_size() {
    case "${GENOME}" in
        human|Human|HUMAN|hg38|GRCh38)
            echo 2913022398
            ;;
        mouse|Mouse|MOUSE|mm39|GRCm39)
            echo 2652783500
            ;;
        *)
            log_error "Unknown genome for effective genome size: ${GENOME}"
            exit 1
            ;;
    esac
}

OUTDIR="${OUTPUT_DIR}/09_deeptools"
DEDUP_DIR="${OUTPUT_DIR}/04_dedup"
setup_output_dirs "${OUTDIR}/bigwig" "${OUTDIR}/heatmaps" "${OUTDIR}/fingerprint"
safe_module_load "${MOD_DEEPTOOLS}"
safe_module_load "${MOD_SAMTOOLS}"

THREADS="${SLURM_CPUS_PER_TASK:-${DEEPTOOLS_CPUS}}"

# -------------------------------------------------------------------------
# Step 1: Generate bigWig files for all samples
# -------------------------------------------------------------------------
log_info "Generating bigWig files for all samples"

ALL_SAMPLES=$(awk -F'\t' 'NR>1 {print $1}' "${SAMPLE_SHEET}")

for SAMPLE_ID in ${ALL_SAMPLES}; do
    BAM_FILE="${DEDUP_DIR}/${SAMPLE_ID}/${SAMPLE_ID}_dedup.bam"

    if [ ! -f "${BAM_FILE}" ]; then
        log_warn "BAM file not found for ${SAMPLE_ID}: ${BAM_FILE}, skipping"
        continue
    fi

    BIGWIG="${OUTDIR}/bigwig/${SAMPLE_ID}.bw"

    if [ -f "${BIGWIG}" ]; then
        log_info "bigWig already exists for ${SAMPLE_ID}, skipping"
        continue
    fi

    log_info "bamCoverage: ${SAMPLE_ID}"
    bamCoverage \
        -b "${BAM_FILE}" \
        -o "${BIGWIG}" \
        --binSize "${DEEPTOOLS_BIN_SIZE}" \
        --normalizeUsing "${DEEPTOOLS_NORMALIZE}" \
        --effectiveGenomeSize "$(get_effective_genome_size)" \
        -p "${THREADS}" \
        --extendReads \
        --ignoreDuplicates
done

# -------------------------------------------------------------------------
# Step 2: computeMatrix and plotHeatmap / plotProfile at TSS
# -------------------------------------------------------------------------
log_info "Computing signal matrix at TSS regions"

# Collect IP bigWig files
IP_BIGWIGS=()
IP_LABELS=()
IP_SAMPLES=$(awk -F'\t' '$3=="IP" && NR>1 {print $1}' "${SAMPLE_SHEET}")

for SAMPLE_ID in ${IP_SAMPLES}; do
    BW="${OUTDIR}/bigwig/${SAMPLE_ID}.bw"
    if [ -f "${BW}" ]; then
        IP_BIGWIGS+=("${BW}")
        IP_LABELS+=("${SAMPLE_ID}")
    fi
done

if [ ${#IP_BIGWIGS[@]} -eq 0 ]; then
    log_warn "No IP bigWig files found, skipping heatmap/profile generation"
else
    # computeMatrix reference-point at TSS
    MATRIX_FILE="${OUTDIR}/heatmaps/tss_matrix.gz"

    computeMatrix reference-point \
        -S "${IP_BIGWIGS[@]}" \
        -R "${GENOME_GTF}" \
        --referencePoint TSS \
        --beforeRegionStartLength "${DEEPTOOLS_BEFORE_START}" \
        --afterRegionStartLength "${DEEPTOOLS_AFTER_END}" \
        --binSize "${DEEPTOOLS_BIN_SIZE}" \
        -p "${THREADS}" \
        --skipZeros \
        -o "${MATRIX_FILE}"

    # plotHeatmap
    log_info "Generating TSS heatmap"
    plotHeatmap \
        -m "${MATRIX_FILE}" \
        -out "${OUTDIR}/heatmaps/tss_heatmap.pdf" \
        --samplesLabel "${IP_LABELS[@]}" \
        --colorMap RdYlBu_r \
        --whatToShow "heatmap and colorbar" \
        --sortUsing mean \
        --missingDataColor "#FFFFFF"

    # plotProfile
    log_info "Generating TSS profile plot"
    plotProfile \
        -m "${MATRIX_FILE}" \
        -out "${OUTDIR}/heatmaps/tss_profile.pdf" \
        --samplesLabel "${IP_LABELS[@]}" \
        --perGroup \
        --colors "#E41A1C" "#377EB8" "#4DAF4A" "#984EA3" "#FF7F00" "#FFFF33"
fi

# -------------------------------------------------------------------------
# Step 3: plotFingerprint for IP vs Input QC
# -------------------------------------------------------------------------
log_info "Generating fingerprint plots"

for SAMPLE_ID in ${IP_SAMPLES}; do
    CONTROL_ID=$(awk -F'\t' -v sid="${SAMPLE_ID}" '$1==sid && $3=="IP" {print $4}' "${SAMPLE_SHEET}")

    if [ -z "${CONTROL_ID}" ]; then
        continue
    fi

    IP_BAM="${DEDUP_DIR}/${SAMPLE_ID}/${SAMPLE_ID}_dedup.bam"
    INPUT_BAM="${DEDUP_DIR}/${CONTROL_ID}/${CONTROL_ID}_dedup.bam"

    if [ ! -f "${IP_BAM}" ] || [ ! -f "${INPUT_BAM}" ]; then
        log_warn "BAM files missing for fingerprint: ${SAMPLE_ID} / ${CONTROL_ID}, skipping"
        continue
    fi

    log_info "plotFingerprint: ${SAMPLE_ID} vs ${CONTROL_ID}"
    plotFingerprint \
        -b "${IP_BAM}" "${INPUT_BAM}" \
        --labels "${SAMPLE_ID}" "${CONTROL_ID}" \
        -p "${THREADS}" \
        --plotFile "${OUTDIR}/fingerprint/${SAMPLE_ID}_fingerprint.pdf" \
        --outRawCounts "${OUTDIR}/fingerprint/${SAMPLE_ID}_fingerprint_counts.txt" \
        --outQualityMetrics "${OUTDIR}/fingerprint/${SAMPLE_ID}_fingerprint_metrics.txt"
done

log_info "deepTools analysis complete"
