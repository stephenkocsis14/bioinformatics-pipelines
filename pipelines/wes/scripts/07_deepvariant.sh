#!/usr/bin/env bash
#SBATCH --job-name=wes_deepvariant
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "DeepVariant — ${SAMPLE_ID}"

OUTDIR="${OUTPUT_DIR}/07_deepvariant/${SAMPLE_ID}"
BQSR_DIR="${OUTPUT_DIR}/05_bqsr/${SAMPLE_ID}"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_DEEPVARIANT}"

INPUT_BAM="${BQSR_DIR}/${SAMPLE_ID}_recal.bam"
check_file_exists "${INPUT_BAM}"
check_file_exists "${GENOME_FASTA}"
check_file_exists "${INTERVALS_BED}"

THREADS="${SLURM_CPUS_PER_TASK:-${DV_CPUS}}"

# -------------------------------------------------------------------------
# DeepVariant for WES — key differences from WGS:
#   --model_type=WES  (uses WES-specific trained model)
#   --regions         (restricts calling to exome intervals)
# -------------------------------------------------------------------------
run_deepvariant \
    --model_type="${DEEPVARIANT_MODEL_TYPE}" \
    --ref="${GENOME_FASTA}" \
    --reads="${INPUT_BAM}" \
    --regions="${INTERVALS_BED}" \
    --output_vcf="${OUTDIR}/${SAMPLE_ID}_deepvariant.vcf.gz" \
    --output_gvcf="${OUTDIR}/${SAMPLE_ID}_deepvariant.g.vcf.gz" \
    --num_shards="${THREADS}" \
    --intermediate_results_dir="${OUTDIR}/tmp"

# Clean up intermediates
rm -rf "${OUTDIR}/tmp"

# Generate stats
safe_module_load "${MOD_BCFTOOLS}"
bcftools stats "${OUTDIR}/${SAMPLE_ID}_deepvariant.vcf.gz" > "${OUTDIR}/${SAMPLE_ID}_deepvariant_stats.txt"

log_info "DeepVariant complete for ${SAMPLE_ID}"
