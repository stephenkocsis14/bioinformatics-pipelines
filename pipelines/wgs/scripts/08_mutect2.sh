#!/usr/bin/env bash
#SBATCH --job-name=wgs_mutect2
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "GATK Mutect2 — ${SAMPLE_ID}"

OUTDIR="${OUTPUT_DIR}/08_mutect2/${SAMPLE_ID}"
BQSR_DIR="${OUTPUT_DIR}/05_bqsr/${SAMPLE_ID}"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_GATK}"

INPUT_BAM="${BQSR_DIR}/${SAMPLE_ID}_recal.bam"
check_file_exists "${INPUT_BAM}"

# Determine sample group from sample sheet (tumor/normal)
SAMPLE_GROUP=$(awk -F'\t' -v sid="${SAMPLE_ID}" '$1==sid {print $2}' "${SAMPLE_SHEET}")
SAMPLE_GROUP="${SAMPLE_GROUP:-tumor}"

log_info "Sample group: ${SAMPLE_GROUP}"

# Build Mutect2 arguments
MUTECT2_ARGS=(
    -I "${INPUT_BAM}"
    -R "${GENOME_FASTA}"
    -O "${OUTDIR}/${SAMPLE_ID}_mutect2_unfiltered.vcf.gz"
    --f1r2-tar-gz "${OUTDIR}/${SAMPLE_ID}_f1r2.tar.gz"
)

# Optional panel of normals
if [ -n "${MUTECT2_PON:-}" ] && [ -f "${MUTECT2_PON}" ]; then
    log_info "Using panel of normals: ${MUTECT2_PON}"
    MUTECT2_ARGS+=(--panel-of-normals "${MUTECT2_PON}")
fi

# Optional gnomAD allele frequencies
if [ -n "${MUTECT2_GNOMAD:-}" ] && [ -f "${MUTECT2_GNOMAD}" ]; then
    log_info "Using gnomAD AF resource: ${MUTECT2_GNOMAD}"
    MUTECT2_ARGS+=(--germline-resource "${MUTECT2_GNOMAD}")
fi

# Run Mutect2
log_info "Running Mutect2 for ${SAMPLE_ID}"
gatk Mutect2 "${MUTECT2_ARGS[@]}"

# Learn read orientation model (for filtering orientation bias artifacts)
log_info "Learning read orientation model for ${SAMPLE_ID}"
gatk LearnReadOrientationModel \
    -I "${OUTDIR}/${SAMPLE_ID}_f1r2.tar.gz" \
    -O "${OUTDIR}/${SAMPLE_ID}_read_orientation_model.tar.gz"

# Get pileup summaries for contamination estimation
log_info "Getting pileup summaries for ${SAMPLE_ID}"
if [ -n "${MUTECT2_GNOMAD:-}" ] && [ -f "${MUTECT2_GNOMAD}" ]; then
    gatk GetPileupSummaries \
        -I "${INPUT_BAM}" \
        -V "${MUTECT2_GNOMAD}" \
        -L "${MUTECT2_GNOMAD}" \
        -O "${OUTDIR}/${SAMPLE_ID}_pileups.table"

    # Calculate contamination
    log_info "Calculating contamination for ${SAMPLE_ID}"
    gatk CalculateContamination \
        -I "${OUTDIR}/${SAMPLE_ID}_pileups.table" \
        -O "${OUTDIR}/${SAMPLE_ID}_contamination.table" \
        --tumor-segmentation "${OUTDIR}/${SAMPLE_ID}_segments.table"

    # FilterMutectCalls with contamination + orientation bias
    log_info "Filtering Mutect2 calls for ${SAMPLE_ID}"
    gatk FilterMutectCalls \
        -R "${GENOME_FASTA}" \
        -V "${OUTDIR}/${SAMPLE_ID}_mutect2_unfiltered.vcf.gz" \
        --ob-priors "${OUTDIR}/${SAMPLE_ID}_read_orientation_model.tar.gz" \
        --contamination-table "${OUTDIR}/${SAMPLE_ID}_contamination.table" \
        --tumor-segmentation "${OUTDIR}/${SAMPLE_ID}_segments.table" \
        -O "${OUTDIR}/${SAMPLE_ID}_mutect2_filtered.vcf.gz"
else
    # FilterMutectCalls without contamination table
    log_info "Filtering Mutect2 calls for ${SAMPLE_ID} (no gnomAD resource)"
    gatk FilterMutectCalls \
        -R "${GENOME_FASTA}" \
        -V "${OUTDIR}/${SAMPLE_ID}_mutect2_unfiltered.vcf.gz" \
        --ob-priors "${OUTDIR}/${SAMPLE_ID}_read_orientation_model.tar.gz" \
        -O "${OUTDIR}/${SAMPLE_ID}_mutect2_filtered.vcf.gz"
fi

# Select PASS variants
gatk SelectVariants \
    -R "${GENOME_FASTA}" \
    -V "${OUTDIR}/${SAMPLE_ID}_mutect2_filtered.vcf.gz" \
    --exclude-filtered \
    -O "${OUTDIR}/${SAMPLE_ID}_mutect2_pass.vcf.gz"

# Variant stats
safe_module_load "${MOD_BCFTOOLS}"
bcftools stats "${OUTDIR}/${SAMPLE_ID}_mutect2_pass.vcf.gz" > "${OUTDIR}/${SAMPLE_ID}_mutect2_stats.txt"

log_info "Mutect2 complete for ${SAMPLE_ID}"
log_info "Filtered VCF: ${OUTDIR}/${SAMPLE_ID}_mutect2_filtered.vcf.gz"
log_info "PASS VCF: ${OUTDIR}/${SAMPLE_ID}_mutect2_pass.vcf.gz"
