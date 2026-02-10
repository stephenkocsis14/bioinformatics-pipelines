#!/usr/bin/env bash
#SBATCH --job-name=wgs_strelka2
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "Strelka2 Somatic Calling — ${SAMPLE_ID}"

OUTDIR="${OUTPUT_DIR}/09_strelka2/${SAMPLE_ID}"
BQSR_DIR="${OUTPUT_DIR}/05_bqsr/${SAMPLE_ID}"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_STRELKA2}"

INPUT_BAM="${BQSR_DIR}/${SAMPLE_ID}_recal.bam"
check_file_exists "${INPUT_BAM}"

THREADS="${SLURM_CPUS_PER_TASK:-${STRELKA2_CPUS}}"

# Determine sample group (tumor/normal) from sample sheet
SAMPLE_GROUP=$(awk -F'\t' -v sid="${SAMPLE_ID}" '$1==sid {print $2}' "${SAMPLE_SHEET}")
SAMPLE_GROUP="${SAMPLE_GROUP:-tumor}"

# Look for a matched normal in the sample sheet
# Convention: normal sample has the same RGSM prefix or is designated as "normal" in group column
NORMAL_BAM=""
if [ "${SAMPLE_GROUP}" = "tumor" ]; then
    # Try to find any normal sample in the cohort for paired calling
    NORMAL_ID=$(awk -F'\t' '$2=="normal" {print $1; exit}' "${SAMPLE_SHEET}")
    if [ -n "${NORMAL_ID}" ]; then
        CANDIDATE_BAM="${OUTPUT_DIR}/05_bqsr/${NORMAL_ID}/${NORMAL_ID}_recal.bam"
        if [ -f "${CANDIDATE_BAM}" ]; then
            NORMAL_BAM="${CANDIDATE_BAM}"
            log_info "Matched normal found: ${NORMAL_ID}"
        fi
    fi
fi

# Build configuration arguments
STRELKA_CONFIG_ARGS=(
    --referenceFasta="${GENOME_FASTA}"
    --runDir="${OUTDIR}/strelka_run"
)

# Add call regions if specified
if [ -n "${STRELKA2_CALL_REGIONS:-}" ] && [ -f "${STRELKA2_CALL_REGIONS}" ]; then
    STRELKA_CONFIG_ARGS+=(--callRegions="${STRELKA2_CALL_REGIONS}")
fi

# Clean up previous run directory if it exists
if [ -d "${OUTDIR}/strelka_run" ]; then
    rm -rf "${OUTDIR}/strelka_run"
fi

if [ -n "${NORMAL_BAM}" ]; then
    # Somatic mode (tumor-normal pair)
    log_info "Running Strelka2 in somatic mode: tumor=${SAMPLE_ID}, normal=${NORMAL_ID}"
    configureStrelkaSomaticWorkflow.py \
        --tumorBam="${INPUT_BAM}" \
        --normalBam="${NORMAL_BAM}" \
        "${STRELKA_CONFIG_ARGS[@]}"
else
    # Germline mode (single sample)
    log_info "Running Strelka2 in germline mode for ${SAMPLE_ID} (no matched normal)"
    configureStrelkaGermlineWorkflow.py \
        --bam="${INPUT_BAM}" \
        "${STRELKA_CONFIG_ARGS[@]}"
fi

# Execute the workflow
log_info "Executing Strelka2 workflow"
"${OUTDIR}/strelka_run/runWorkflow.py" \
    -m local \
    -j "${THREADS}"

# Copy results to sample output directory
if [ -n "${NORMAL_BAM}" ]; then
    # Somatic results
    cp "${OUTDIR}/strelka_run/results/variants/somatic.snvs.vcf.gz"* "${OUTDIR}/" 2>/dev/null || true
    cp "${OUTDIR}/strelka_run/results/variants/somatic.indels.vcf.gz"* "${OUTDIR}/" 2>/dev/null || true
    log_info "Somatic SNVs: ${OUTDIR}/somatic.snvs.vcf.gz"
    log_info "Somatic INDELs: ${OUTDIR}/somatic.indels.vcf.gz"
else
    # Germline results
    cp "${OUTDIR}/strelka_run/results/variants/variants.vcf.gz"* "${OUTDIR}/" 2>/dev/null || true
    cp "${OUTDIR}/strelka_run/results/variants/genome.vcf.gz"* "${OUTDIR}/" 2>/dev/null || true
    log_info "Germline variants: ${OUTDIR}/variants.vcf.gz"
fi

# Variant stats
safe_module_load "${MOD_BCFTOOLS}"
for vcf in "${OUTDIR}"/*.vcf.gz; do
    [ -f "${vcf}" ] || continue
    bcftools stats "${vcf}" > "${vcf%.vcf.gz}_stats.txt"
done

log_info "Strelka2 complete for ${SAMPLE_ID}"
