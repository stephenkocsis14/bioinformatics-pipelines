#!/usr/bin/env bash
#SBATCH --job-name=wgs_annovar
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

log_step "ANNOVAR Annotation — All VCFs"

OUTDIR="${OUTPUT_DIR}/13_annovar"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_ANNOVAR}"

# ANNOVAR annotation function
run_annovar_annotation() {
    local input_vcf="${1:?Usage: run_annovar_annotation <input_vcf> <output_prefix>}"
    local output_prefix="${2:?Usage: run_annovar_annotation <input_vcf> <output_prefix>}"

    if [ ! -f "${input_vcf}" ]; then
        log_warn "Input VCF not found, skipping: ${input_vcf}"
        return 0
    fi

    log_info "Annotating with ANNOVAR: ${input_vcf}"
    table_annovar.pl \
        "${input_vcf}" \
        "${ANNOVAR_DB}" \
        -buildver "${ANNOVAR_BUILDVER}" \
        -out "${output_prefix}" \
        -remove \
        -protocol "${ANNOVAR_PROTOCOL}" \
        -operation "${ANNOVAR_OPERATION}" \
        -nastring . \
        -vcfinput \
        -polish

    log_info "ANNOVAR output: ${output_prefix}.${ANNOVAR_BUILDVER}_multianno.vcf"
    log_info "ANNOVAR table: ${output_prefix}.${ANNOVAR_BUILDVER}_multianno.txt"
}

# Track annotation count
ANNOTATED=0

# ============================================================================
# Annotate HaplotypeCaller filtered VCFs
# ============================================================================
HC_FILTERED="${OUTPUT_DIR}/06_haplotypecaller/filtered"
if [ -d "${HC_FILTERED}" ]; then
    HC_ANNOVAR_DIR="${OUTDIR}/haplotypecaller"
    setup_output_dirs "${HC_ANNOVAR_DIR}"

    for vcf in "${HC_FILTERED}"/*_pass.vcf.gz "${HC_FILTERED}"/cohort_pass.vcf.gz; do
        [ -f "${vcf}" ] || continue
        BASENAME=$(basename "${vcf}" .vcf.gz)
        run_annovar_annotation "${vcf}" "${HC_ANNOVAR_DIR}/${BASENAME}"
        ANNOTATED=$((ANNOTATED + 1))
    done
fi

# ============================================================================
# Annotate DeepVariant VCFs
# ============================================================================
DV_DIR="${OUTPUT_DIR}/07_deepvariant"
if [ -d "${DV_DIR}" ]; then
    DV_ANNOVAR_DIR="${OUTDIR}/deepvariant"
    setup_output_dirs "${DV_ANNOVAR_DIR}"

    for sample_dir in "${DV_DIR}"/*/; do
        [ -d "${sample_dir}" ] || continue
        SAMPLE=$(basename "${sample_dir}")
        VCF="${sample_dir}/${SAMPLE}_deepvariant.vcf.gz"
        if [ -f "${VCF}" ]; then
            run_annovar_annotation "${VCF}" "${DV_ANNOVAR_DIR}/${SAMPLE}_deepvariant"
            ANNOTATED=$((ANNOTATED + 1))
        fi
    done
fi

# ============================================================================
# Annotate Mutect2 filtered VCFs
# ============================================================================
M2_DIR="${OUTPUT_DIR}/08_mutect2"
if [ -d "${M2_DIR}" ]; then
    M2_ANNOVAR_DIR="${OUTDIR}/mutect2"
    setup_output_dirs "${M2_ANNOVAR_DIR}"

    for sample_dir in "${M2_DIR}"/*/; do
        [ -d "${sample_dir}" ] || continue
        SAMPLE=$(basename "${sample_dir}")
        VCF="${sample_dir}/${SAMPLE}_mutect2_pass.vcf.gz"
        if [ -f "${VCF}" ]; then
            run_annovar_annotation "${VCF}" "${M2_ANNOVAR_DIR}/${SAMPLE}_mutect2"
            ANNOTATED=$((ANNOTATED + 1))
        fi
    done
fi

# ============================================================================
# Annotate Strelka2 VCFs
# ============================================================================
S2_DIR="${OUTPUT_DIR}/09_strelka2"
if [ -d "${S2_DIR}" ]; then
    S2_ANNOVAR_DIR="${OUTDIR}/strelka2"
    setup_output_dirs "${S2_ANNOVAR_DIR}"

    for sample_dir in "${S2_DIR}"/*/; do
        [ -d "${sample_dir}" ] || continue
        SAMPLE=$(basename "${sample_dir}")
        for vcf in "${sample_dir}"/somatic.*.vcf.gz "${sample_dir}"/variants.vcf.gz; do
            [ -f "${vcf}" ] || continue
            BASENAME=$(basename "${vcf}" .vcf.gz)
            run_annovar_annotation "${vcf}" "${S2_ANNOVAR_DIR}/${SAMPLE}_${BASENAME}"
            ANNOTATED=$((ANNOTATED + 1))
        done
    done
fi

if [ "${ANNOTATED}" -eq 0 ]; then
    log_warn "No VCF files found to annotate. Ensure upstream variant callers have completed."
else
    log_info "ANNOVAR annotation complete. Annotated ${ANNOTATED} VCF file(s)."
fi

log_info "ANNOVAR results directory: ${OUTDIR}"
