#!/usr/bin/env bash
#SBATCH --job-name=wes_vep
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "VEP Annotation — ${SAMPLE_ID}"

OUTDIR="${OUTPUT_DIR}/12_vep/${SAMPLE_ID}"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_VEP}"

THREADS="${SLURM_CPUS_PER_TASK:-${VEP_CPUS}}"

# -------------------------------------------------------------------------
# Collect all VCFs to annotate
# -------------------------------------------------------------------------
declare -A VCF_SOURCES
VCF_SOURCES=(
    ["haplotypecaller"]="${OUTPUT_DIR}/06_haplotypecaller/${SAMPLE_ID}/${SAMPLE_ID}_filtered.vcf.gz"
    ["deepvariant"]="${OUTPUT_DIR}/07_deepvariant/${SAMPLE_ID}/${SAMPLE_ID}_deepvariant.vcf.gz"
    ["mutect2"]="${OUTPUT_DIR}/08_mutect2/${SAMPLE_ID}/${SAMPLE_ID}_mutect2_pass.vcf.gz"
)

# Add Strelka2 VCFs if they exist
if [ -f "${OUTPUT_DIR}/09_strelka2/${SAMPLE_ID}/${SAMPLE_ID}_strelka2_snvs.vcf.gz" ]; then
    VCF_SOURCES["strelka2_snvs"]="${OUTPUT_DIR}/09_strelka2/${SAMPLE_ID}/${SAMPLE_ID}_strelka2_snvs.vcf.gz"
fi
if [ -f "${OUTPUT_DIR}/09_strelka2/${SAMPLE_ID}/${SAMPLE_ID}_strelka2_indels.vcf.gz" ]; then
    VCF_SOURCES["strelka2_indels"]="${OUTPUT_DIR}/09_strelka2/${SAMPLE_ID}/${SAMPLE_ID}_strelka2_indels.vcf.gz"
fi
if [ -f "${OUTPUT_DIR}/09_strelka2/${SAMPLE_ID}/${SAMPLE_ID}_strelka2_variants.vcf.gz" ]; then
    VCF_SOURCES["strelka2_variants"]="${OUTPUT_DIR}/09_strelka2/${SAMPLE_ID}/${SAMPLE_ID}_strelka2_variants.vcf.gz"
fi

# -------------------------------------------------------------------------
# Run VEP on each VCF
# -------------------------------------------------------------------------
ANNOTATED_COUNT=0

for caller in "${!VCF_SOURCES[@]}"; do
    INPUT_VCF="${VCF_SOURCES[${caller}]}"

    if [ ! -f "${INPUT_VCF}" ]; then
        log_warn "VCF not found for ${caller}: ${INPUT_VCF} — skipping"
        continue
    fi

    OUTPUT_VCF="${OUTDIR}/${SAMPLE_ID}_${caller}_vep.vcf.gz"

    log_info "Annotating ${caller} VCF: ${INPUT_VCF}"

    vep \
        --input_file "${INPUT_VCF}" \
        --output_file "${OUTPUT_VCF}" \
        --species "${VEP_SPECIES}" \
        --assembly "${VEP_ASSEMBLY}" \
        --fasta "${GENOME_FASTA}" \
        --dir_cache "${VEP_CACHE}" \
        --fork "${THREADS}" \
        --format vcf \
        --compress_output bgzip \
        ${VEP_EXTRA_FLAGS} \
        --force_overwrite \
        --stats_file "${OUTDIR}/${SAMPLE_ID}_${caller}_vep_stats.html"

    # Index the annotated VCF
    safe_module_load "${MOD_BCFTOOLS}"
    bcftools index -t "${OUTPUT_VCF}"

    ANNOTATED_COUNT=$((ANNOTATED_COUNT + 1))
    log_info "VEP annotation complete for ${caller}"
done

if [ "${ANNOTATED_COUNT}" -eq 0 ]; then
    log_warn "No VCFs were annotated for ${SAMPLE_ID}. Ensure upstream callers have completed."
fi

log_info "VEP annotation complete for ${SAMPLE_ID} (${ANNOTATED_COUNT} VCFs annotated)"
