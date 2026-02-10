#!/usr/bin/env bash
#SBATCH --job-name=wgs_deepvariant
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "DeepVariant — ${SAMPLE_ID}"

OUTDIR="${OUTPUT_DIR}/07_deepvariant/${SAMPLE_ID}"
BQSR_DIR="${OUTPUT_DIR}/05_bqsr/${SAMPLE_ID}"
setup_output_dirs "${OUTDIR}" "${OUTDIR}/intermediate"
safe_module_load "${MOD_DEEPVARIANT}"

INPUT_BAM="${BQSR_DIR}/${SAMPLE_ID}_recal.bam"
check_file_exists "${INPUT_BAM}"

THREADS="${SLURM_CPUS_PER_TASK:-${DV_CPUS}}"

# DeepVariant run_deepvariant
# Supports cpu or gpu mode via DEEPVARIANT_MODE config
if [ "${DEEPVARIANT_MODE}" = "gpu" ]; then
    log_info "Running DeepVariant in GPU mode for ${SAMPLE_ID}"
    run_deepvariant \
        --model_type="${DEEPVARIANT_MODEL_TYPE}" \
        --ref="${GENOME_FASTA}" \
        --reads="${INPUT_BAM}" \
        --output_vcf="${OUTDIR}/${SAMPLE_ID}_deepvariant.vcf.gz" \
        --output_gvcf="${OUTDIR}/${SAMPLE_ID}_deepvariant.g.vcf.gz" \
        --intermediate_results_dir="${OUTDIR}/intermediate" \
        --num_shards="${THREADS}"
else
    log_info "Running DeepVariant in CPU mode for ${SAMPLE_ID}"
    run_deepvariant \
        --model_type="${DEEPVARIANT_MODEL_TYPE}" \
        --ref="${GENOME_FASTA}" \
        --reads="${INPUT_BAM}" \
        --output_vcf="${OUTDIR}/${SAMPLE_ID}_deepvariant.vcf.gz" \
        --output_gvcf="${OUTDIR}/${SAMPLE_ID}_deepvariant.g.vcf.gz" \
        --intermediate_results_dir="${OUTDIR}/intermediate" \
        --num_shards="${THREADS}"
fi

# Generate variant stats
safe_module_load "${MOD_BCFTOOLS}"
bcftools stats "${OUTDIR}/${SAMPLE_ID}_deepvariant.vcf.gz" > "${OUTDIR}/${SAMPLE_ID}_deepvariant_stats.txt"

log_info "DeepVariant complete for ${SAMPLE_ID}"
log_info "VCF: ${OUTDIR}/${SAMPLE_ID}_deepvariant.vcf.gz"
log_info "gVCF: ${OUTDIR}/${SAMPLE_ID}_deepvariant.g.vcf.gz"
