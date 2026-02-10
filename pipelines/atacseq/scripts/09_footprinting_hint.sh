#!/usr/bin/env bash
#SBATCH --job-name=atac_footprint
set -euo pipefail

# =============================================================================
# 09_footprinting_hint.sh — Transcription factor footprinting with HINT-ATAC
# Single job: loops over all samples
# Performs TF footprinting on ATAC-seq peak regions using HINT-ATAC from the
# Regulatory Genomics Toolbox (RGT). Generates footprint calls and depth plots.
# Usage: sbatch 09_footprinting_hint.sh <sample_list.txt>
# =============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
log_step "HINT-ATAC Footprinting — All Samples"

OUTDIR="${OUTPUT_DIR}/09_footprinting"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_HINT}"
safe_module_load "${MOD_SAMTOOLS}"

THREADS="${SLURM_CPUS_PER_TASK:-${FOOTPRINT_CPUS}}"

# ---------------------------------------------------------------------------
# Process each sample
# ---------------------------------------------------------------------------
while IFS= read -r SAMPLE_ID; do
    log_info "Processing footprints for ${SAMPLE_ID}..."

    SAMPLE_OUTDIR="${OUTDIR}/${SAMPLE_ID}"
    setup_output_dirs "${SAMPLE_OUTDIR}"

    DEDUP_BAM="${OUTPUT_DIR}/04_dedup/${SAMPLE_ID}/${SAMPLE_ID}_dedup.bam"
    PEAK_FILE="${OUTPUT_DIR}/05_peaks_macs2/${SAMPLE_ID}/${SAMPLE_ID}_peaks.narrowPeak"

    # Verify inputs exist
    if [ ! -f "${DEDUP_BAM}" ]; then
        log_warn "BAM not found for ${SAMPLE_ID}: ${DEDUP_BAM}. Skipping."
        continue
    fi
    if [ ! -f "${PEAK_FILE}" ]; then
        log_warn "Peak file not found for ${SAMPLE_ID}: ${PEAK_FILE}. Skipping."
        continue
    fi

    # Convert narrowPeak to BED for HINT input (first 3 columns + name)
    PEAKS_BED="${SAMPLE_OUTDIR}/${SAMPLE_ID}_peaks.bed"
    awk 'BEGIN{OFS="\t"} {print $1, $2, $3, $4, $5, "."}' "${PEAK_FILE}" > "${PEAKS_BED}"

    # -------------------------------------------------------------------
    # Run HINT-ATAC footprinting
    # -------------------------------------------------------------------
    log_info "Running HINT-ATAC footprinting for ${SAMPLE_ID}..."
    rgt-hint footprinting \
        --atac-seq \
        --paired-end \
        --organism "${HINT_ORGANISM}" \
        --output-location "${SAMPLE_OUTDIR}" \
        --output-prefix "${SAMPLE_ID}" \
        "${DEDUP_BAM}" \
        "${PEAKS_BED}"

    FOOTPRINT_BED="${SAMPLE_OUTDIR}/${SAMPLE_ID}.bed"

    if [ -f "${FOOTPRINT_BED}" ]; then
        FP_COUNT=$(wc -l < "${FOOTPRINT_BED}")
        log_info "Footprints found for ${SAMPLE_ID}: ${FP_COUNT}"
    else
        log_warn "No footprint output for ${SAMPLE_ID}"
        continue
    fi

    # -------------------------------------------------------------------
    # Generate footprint depth plots (differential)
    # -------------------------------------------------------------------
    log_info "Generating footprint depth plot for ${SAMPLE_ID}..."
    rgt-hint tracks \
        --bc \
        --bigWig \
        --organism "${HINT_ORGANISM}" \
        --output-location "${SAMPLE_OUTDIR}" \
        --output-prefix "${SAMPLE_ID}_tracks" \
        "${DEDUP_BAM}" \
        "${PEAKS_BED}"

    # -------------------------------------------------------------------
    # Motif matching (if motif DB is provided)
    # -------------------------------------------------------------------
    if [ -n "${HINT_MOTIF_DB}" ] && [ -f "${HINT_MOTIF_DB}" ]; then
        log_info "Running motif matching for ${SAMPLE_ID}..."
        rgt-motifanalysis matching \
            --organism "${HINT_ORGANISM}" \
            --input-files "${FOOTPRINT_BED}" \
            --output-location "${SAMPLE_OUTDIR}/motif_matching" \
            --motif-dbs "${HINT_MOTIF_DB}"

        log_info "Motif matching complete for ${SAMPLE_ID}"
    else
        log_info "No motif DB configured. Skipping motif matching for ${SAMPLE_ID}."
    fi

done < "${SAMPLE_LIST}"

# ---------------------------------------------------------------------------
# Summary across samples
# ---------------------------------------------------------------------------
{
    echo -e "sample_id\tfootprint_count"
    while IFS= read -r SAMPLE_ID; do
        FP_FILE="${OUTDIR}/${SAMPLE_ID}/${SAMPLE_ID}.bed"
        if [ -f "${FP_FILE}" ]; then
            echo -e "${SAMPLE_ID}\t$(wc -l < "${FP_FILE}")"
        else
            echo -e "${SAMPLE_ID}\t0"
        fi
    done < "${SAMPLE_LIST}"
} > "${OUTDIR}/footprint_summary.tsv"

log_info "HINT-ATAC footprinting complete for all samples"
