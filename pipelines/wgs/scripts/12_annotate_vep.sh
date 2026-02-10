#!/usr/bin/env bash
#SBATCH --job-name=wgs_vep
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

log_step "VEP Annotation — All VCFs"

OUTDIR="${OUTPUT_DIR}/12_vep"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_VEP}"

# VEP annotation function
run_vep_annotation() {
    local input_vcf="${1:?Usage: run_vep_annotation <input_vcf> <output_vcf>}"
    local output_vcf="${2:?Usage: run_vep_annotation <input_vcf> <output_vcf>}"

    if [ ! -f "${input_vcf}" ]; then
        log_warn "Input VCF not found, skipping: ${input_vcf}"
        return 0
    fi

    log_info "Annotating: ${input_vcf}"
    vep \
        --input_file "${input_vcf}" \
        --output_file "${output_vcf}" \
        --species "${VEP_SPECIES}" \
        --assembly "${VEP_ASSEMBLY}" \
        --fasta "${GENOME_FASTA}" \
        --dir_cache "${VEP_CACHE}" \
        --fork "${SLURM_CPUS_PER_TASK:-${VEP_CPUS}}" \
        ${VEP_EXTRA_FLAGS} \
        --stats_file "${output_vcf%.vcf.gz}_stats.html" \
        --warning_file "${output_vcf%.vcf.gz}_warnings.txt" \
        --force_overwrite \
        --compress_output bgzip

    # Index the output VCF
    if [ -f "${output_vcf}" ]; then
        tabix -p vcf "${output_vcf}"
        log_info "VEP output: ${output_vcf}"
    fi
}

# Track annotation count
ANNOTATED=0

# ============================================================================
# Annotate HaplotypeCaller filtered VCFs
# ============================================================================
HC_FILTERED="${OUTPUT_DIR}/06_haplotypecaller/filtered"
if [ -d "${HC_FILTERED}" ]; then
    HC_VEP_DIR="${OUTDIR}/haplotypecaller"
    setup_output_dirs "${HC_VEP_DIR}"

    for vcf in "${HC_FILTERED}"/*_pass.vcf.gz "${HC_FILTERED}"/cohort_pass.vcf.gz; do
        [ -f "${vcf}" ] || continue
        BASENAME=$(basename "${vcf}" .vcf.gz)
        run_vep_annotation "${vcf}" "${HC_VEP_DIR}/${BASENAME}_vep.vcf.gz"
        ANNOTATED=$((ANNOTATED + 1))
    done
fi

# ============================================================================
# Annotate DeepVariant VCFs
# ============================================================================
DV_DIR="${OUTPUT_DIR}/07_deepvariant"
if [ -d "${DV_DIR}" ]; then
    DV_VEP_DIR="${OUTDIR}/deepvariant"
    setup_output_dirs "${DV_VEP_DIR}"

    for sample_dir in "${DV_DIR}"/*/; do
        [ -d "${sample_dir}" ] || continue
        SAMPLE=$(basename "${sample_dir}")
        VCF="${sample_dir}/${SAMPLE}_deepvariant.vcf.gz"
        if [ -f "${VCF}" ]; then
            run_vep_annotation "${VCF}" "${DV_VEP_DIR}/${SAMPLE}_deepvariant_vep.vcf.gz"
            ANNOTATED=$((ANNOTATED + 1))
        fi
    done
fi

# ============================================================================
# Annotate Mutect2 filtered VCFs
# ============================================================================
M2_DIR="${OUTPUT_DIR}/08_mutect2"
if [ -d "${M2_DIR}" ]; then
    M2_VEP_DIR="${OUTDIR}/mutect2"
    setup_output_dirs "${M2_VEP_DIR}"

    for sample_dir in "${M2_DIR}"/*/; do
        [ -d "${sample_dir}" ] || continue
        SAMPLE=$(basename "${sample_dir}")
        VCF="${sample_dir}/${SAMPLE}_mutect2_pass.vcf.gz"
        if [ -f "${VCF}" ]; then
            run_vep_annotation "${VCF}" "${M2_VEP_DIR}/${SAMPLE}_mutect2_vep.vcf.gz"
            ANNOTATED=$((ANNOTATED + 1))
        fi
    done
fi

# ============================================================================
# Annotate Strelka2 VCFs
# ============================================================================
S2_DIR="${OUTPUT_DIR}/09_strelka2"
if [ -d "${S2_DIR}" ]; then
    S2_VEP_DIR="${OUTDIR}/strelka2"
    setup_output_dirs "${S2_VEP_DIR}"

    for sample_dir in "${S2_DIR}"/*/; do
        [ -d "${sample_dir}" ] || continue
        SAMPLE=$(basename "${sample_dir}")
        for vcf in "${sample_dir}"/somatic.*.vcf.gz "${sample_dir}"/variants.vcf.gz; do
            [ -f "${vcf}" ] || continue
            BASENAME=$(basename "${vcf}" .vcf.gz)
            run_vep_annotation "${vcf}" "${S2_VEP_DIR}/${SAMPLE}_${BASENAME}_vep.vcf.gz"
            ANNOTATED=$((ANNOTATED + 1))
        done
    done
fi

if [ "${ANNOTATED}" -eq 0 ]; then
    log_warn "No VCF files found to annotate. Ensure upstream variant callers have completed."
else
    log_info "VEP annotation complete. Annotated ${ANNOTATED} VCF file(s)."
fi

log_info "VEP results directory: ${OUTDIR}"
