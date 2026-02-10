#!/usr/bin/env bash
#SBATCH --job-name=wgs_manta
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "Manta SV Calling — ${SAMPLE_ID}"

OUTDIR="${OUTPUT_DIR}/10_manta/${SAMPLE_ID}"
BQSR_DIR="${OUTPUT_DIR}/05_bqsr/${SAMPLE_ID}"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_MANTA}"

INPUT_BAM="${BQSR_DIR}/${SAMPLE_ID}_recal.bam"
check_file_exists "${INPUT_BAM}"

THREADS="${SLURM_CPUS_PER_TASK:-${MANTA_CPUS}}"

# Determine sample group (tumor/normal) from sample sheet
SAMPLE_GROUP=$(awk -F'\t' -v sid="${SAMPLE_ID}" '$1==sid {print $2}' "${SAMPLE_SHEET}")
SAMPLE_GROUP="${SAMPLE_GROUP:-tumor}"

# Look for matched normal
NORMAL_BAM=""
if [ "${SAMPLE_GROUP}" = "tumor" ]; then
    NORMAL_ID=$(awk -F'\t' '$2=="normal" {print $1; exit}' "${SAMPLE_SHEET}")
    if [ -n "${NORMAL_ID}" ]; then
        CANDIDATE_BAM="${OUTPUT_DIR}/05_bqsr/${NORMAL_ID}/${NORMAL_ID}_recal.bam"
        if [ -f "${CANDIDATE_BAM}" ]; then
            NORMAL_BAM="${CANDIDATE_BAM}"
            log_info "Matched normal found: ${NORMAL_ID}"
        fi
    fi
fi

# Build Manta configuration arguments
MANTA_CONFIG_ARGS=(
    --referenceFasta="${GENOME_FASTA}"
    --runDir="${OUTDIR}/manta_run"
)

# Add call regions if specified
if [ -n "${STRELKA2_CALL_REGIONS:-}" ] && [ -f "${STRELKA2_CALL_REGIONS}" ]; then
    MANTA_CONFIG_ARGS+=(--callRegions="${STRELKA2_CALL_REGIONS}")
fi

# Clean up previous run directory if it exists
if [ -d "${OUTDIR}/manta_run" ]; then
    rm -rf "${OUTDIR}/manta_run"
fi

if [ -n "${NORMAL_BAM}" ]; then
    # Somatic mode (tumor-normal pair)
    log_info "Running Manta in somatic mode: tumor=${SAMPLE_ID}, normal=${NORMAL_ID}"
    configManta.py \
        --tumorBam="${INPUT_BAM}" \
        --normalBam="${NORMAL_BAM}" \
        "${MANTA_CONFIG_ARGS[@]}"
else
    # Single-sample mode
    log_info "Running Manta in single-sample mode for ${SAMPLE_ID}"
    configManta.py \
        --bam="${INPUT_BAM}" \
        "${MANTA_CONFIG_ARGS[@]}"
fi

# Execute the workflow
log_info "Executing Manta workflow"
"${OUTDIR}/manta_run/runWorkflow.py" \
    -m local \
    -j "${THREADS}"

# Copy results to sample output directory
RESULTS_DIR="${OUTDIR}/manta_run/results/variants"
if [ -d "${RESULTS_DIR}" ]; then
    for vcf in "${RESULTS_DIR}"/*.vcf.gz; do
        [ -f "${vcf}" ] || continue
        cp "${vcf}" "${vcf}.tbi" "${OUTDIR}/" 2>/dev/null || true
    done
fi

# Log available outputs
if [ -n "${NORMAL_BAM}" ]; then
    log_info "Somatic SVs: ${OUTDIR}/somaticSV.vcf.gz"
    log_info "Candidate SVs: ${OUTDIR}/candidateSV.vcf.gz"
    log_info "Candidate small indels: ${OUTDIR}/candidateSmallIndels.vcf.gz"
else
    log_info "Diploid SVs: ${OUTDIR}/diploidSV.vcf.gz"
    log_info "Candidate SVs: ${OUTDIR}/candidateSV.vcf.gz"
    log_info "Candidate small indels: ${OUTDIR}/candidateSmallIndels.vcf.gz"
fi

# Variant stats
safe_module_load "${MOD_BCFTOOLS}"
for vcf in "${OUTDIR}"/*.vcf.gz; do
    [ -f "${vcf}" ] || continue
    BASENAME=$(basename "${vcf}" .vcf.gz)
    bcftools stats "${vcf}" > "${OUTDIR}/${BASENAME}_stats.txt"
done

log_info "Manta SV calling complete for ${SAMPLE_ID}"
