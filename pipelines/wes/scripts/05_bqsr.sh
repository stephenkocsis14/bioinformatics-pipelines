#!/usr/bin/env bash
#SBATCH --job-name=wes_bqsr
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "GATK BQSR — ${SAMPLE_ID}"

OUTDIR="${OUTPUT_DIR}/05_bqsr/${SAMPLE_ID}"
DEDUP_DIR="${OUTPUT_DIR}/04_dedup/${SAMPLE_ID}"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_GATK}"
safe_module_load "${MOD_SAMTOOLS}"

INPUT_BAM="${DEDUP_DIR}/${SAMPLE_ID}_dedup.bam"
check_file_exists "${INPUT_BAM}"
check_file_exists "${GENOME_FASTA}"
check_file_exists "${INTERVALS_BED}"

# Build known-sites arguments
KNOWN_SITES_ARGS=""
if [ -n "${BQSR_KNOWN_SITES}" ]; then
    for ks in ${BQSR_KNOWN_SITES}; do
        KNOWN_SITES_ARGS="${KNOWN_SITES_ARGS} --known-sites ${ks}"
    done
else
    # Use defaults from genome_refs.sh
    [ -n "${DBSNP:-}" ] && KNOWN_SITES_ARGS="${KNOWN_SITES_ARGS} --known-sites ${DBSNP}"
    [ -n "${KNOWN_INDELS:-}" ] && KNOWN_SITES_ARGS="${KNOWN_SITES_ARGS} --known-sites ${KNOWN_INDELS}"
fi

if [ -z "${KNOWN_SITES_ARGS}" ]; then
    log_error "No known sites configured for BQSR. Set BQSR_KNOWN_SITES or ensure DBSNP/KNOWN_INDELS are set."
    exit 1
fi

# Step 1: BaseRecalibrator — restricted to exome intervals
gatk BaseRecalibrator \
    -I "${INPUT_BAM}" \
    -R "${GENOME_FASTA}" \
    -L "${INTERVALS_BED}" \
    --interval-padding "${INTERVAL_PADDING}" \
    ${KNOWN_SITES_ARGS} \
    -O "${OUTDIR}/${SAMPLE_ID}_recal_data.table"

# Step 2: ApplyBQSR — restricted to exome intervals
gatk ApplyBQSR \
    -I "${INPUT_BAM}" \
    -R "${GENOME_FASTA}" \
    -L "${INTERVALS_BED}" \
    --interval-padding "${INTERVAL_PADDING}" \
    --bqsr-recal-file "${OUTDIR}/${SAMPLE_ID}_recal_data.table" \
    -O "${OUTDIR}/${SAMPLE_ID}_recal.bam"

# Index the recalibrated BAM
samtools index -@ "${SLURM_CPUS_PER_TASK:-${BQSR_CPUS}}" "${OUTDIR}/${SAMPLE_ID}_recal.bam"

# Optional: Generate post-recalibration table for AnalyzeCovariates
gatk BaseRecalibrator \
    -I "${OUTDIR}/${SAMPLE_ID}_recal.bam" \
    -R "${GENOME_FASTA}" \
    -L "${INTERVALS_BED}" \
    --interval-padding "${INTERVAL_PADDING}" \
    ${KNOWN_SITES_ARGS} \
    -O "${OUTDIR}/${SAMPLE_ID}_recal_data_post.table"

# AnalyzeCovariates — compare before/after
gatk AnalyzeCovariates \
    -before "${OUTDIR}/${SAMPLE_ID}_recal_data.table" \
    -after "${OUTDIR}/${SAMPLE_ID}_recal_data_post.table" \
    -plots "${OUTDIR}/${SAMPLE_ID}_recalibration_plots.pdf" || \
    log_warn "AnalyzeCovariates plotting failed (non-fatal — requires R). Tables still generated."

log_info "BQSR complete for ${SAMPLE_ID}"
