#!/usr/bin/env bash
#SBATCH --job-name=wgs_haplotypecaller
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
MODE="${2:-per_sample}"  # "per_sample" (array job) or "joint" (single job)

# ============================================================================
# Per-sample HaplotypeCaller in GVCF mode (array job)
# ============================================================================
if [ "${MODE}" = "per_sample" ]; then
    SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
    log_step "GATK HaplotypeCaller (GVCF) — ${SAMPLE_ID}"

    OUTDIR="${OUTPUT_DIR}/06_haplotypecaller/gvcfs"
    BQSR_DIR="${OUTPUT_DIR}/05_bqsr/${SAMPLE_ID}"
    setup_output_dirs "${OUTDIR}"
    safe_module_load "${MOD_GATK}"

    INPUT_BAM="${BQSR_DIR}/${SAMPLE_ID}_recal.bam"
    check_file_exists "${INPUT_BAM}"

    gatk HaplotypeCaller \
        -I "${INPUT_BAM}" \
        -R "${GENOME_FASTA}" \
        -ERC "${HAPLOTYPECALLER_ERC}" \
        -O "${OUTDIR}/${SAMPLE_ID}.g.vcf.gz"

    log_info "HaplotypeCaller GVCF complete for ${SAMPLE_ID}"

# ============================================================================
# Joint genotyping + filtering (single job, run after all per-sample GVCFs)
# ============================================================================
elif [ "${MODE}" = "joint" ]; then
    log_step "GATK Joint Genotyping + Filtering"

    GVCF_DIR="${OUTPUT_DIR}/06_haplotypecaller/gvcfs"
    JOINT_DIR="${OUTPUT_DIR}/06_haplotypecaller/joint"
    FILTER_DIR="${OUTPUT_DIR}/06_haplotypecaller/filtered"
    setup_output_dirs "${JOINT_DIR}" "${FILTER_DIR}"
    safe_module_load "${MOD_GATK}"

    # Build GVCF input arguments from all available GVCFs
    GVCF_ARGS=""
    for gvcf in "${GVCF_DIR}"/*.g.vcf.gz; do
        check_file_exists "${gvcf}"
        GVCF_ARGS="${GVCF_ARGS} -V ${gvcf}"
    done

    if [ -z "${GVCF_ARGS}" ]; then
        log_error "No GVCF files found in ${GVCF_DIR}"
        exit 1
    fi

    # CombineGVCFs
    log_info "Running CombineGVCFs"
    gatk CombineGVCFs \
        -R "${GENOME_FASTA}" \
        ${GVCF_ARGS} \
        -O "${JOINT_DIR}/cohort.g.vcf.gz"

    # GenotypeGVCFs
    log_info "Running GenotypeGVCFs"
    gatk GenotypeGVCFs \
        -R "${GENOME_FASTA}" \
        -V "${JOINT_DIR}/cohort.g.vcf.gz" \
        -O "${JOINT_DIR}/cohort_genotyped.vcf.gz"

    # ========================================================================
    # Variant filtering
    # ========================================================================
    if [ "${VQSR_OR_HARD_FILTER}" = "hard" ]; then
        log_info "Applying hard filters"

        # Extract SNPs
        gatk SelectVariants \
            -R "${GENOME_FASTA}" \
            -V "${JOINT_DIR}/cohort_genotyped.vcf.gz" \
            --select-type-to-include SNP \
            -O "${FILTER_DIR}/cohort_snps_raw.vcf.gz"

        # Filter SNPs
        gatk VariantFiltration \
            -R "${GENOME_FASTA}" \
            -V "${FILTER_DIR}/cohort_snps_raw.vcf.gz" \
            --filter-expression "${HARD_FILTER_SNP}" \
            --filter-name "SNP_HARD_FILTER" \
            -O "${FILTER_DIR}/cohort_snps_filtered.vcf.gz"

        # Extract INDELs
        gatk SelectVariants \
            -R "${GENOME_FASTA}" \
            -V "${JOINT_DIR}/cohort_genotyped.vcf.gz" \
            --select-type-to-include INDEL \
            -O "${FILTER_DIR}/cohort_indels_raw.vcf.gz"

        # Filter INDELs
        gatk VariantFiltration \
            -R "${GENOME_FASTA}" \
            -V "${FILTER_DIR}/cohort_indels_raw.vcf.gz" \
            --filter-expression "${HARD_FILTER_INDEL}" \
            --filter-name "INDEL_HARD_FILTER" \
            -O "${FILTER_DIR}/cohort_indels_filtered.vcf.gz"

        # Merge filtered SNPs and INDELs
        gatk MergeVcfs \
            -I "${FILTER_DIR}/cohort_snps_filtered.vcf.gz" \
            -I "${FILTER_DIR}/cohort_indels_filtered.vcf.gz" \
            -O "${FILTER_DIR}/cohort_filtered.vcf.gz"

        # Select only PASS variants
        gatk SelectVariants \
            -R "${GENOME_FASTA}" \
            -V "${FILTER_DIR}/cohort_filtered.vcf.gz" \
            --exclude-filtered \
            -O "${FILTER_DIR}/cohort_pass.vcf.gz"

    elif [ "${VQSR_OR_HARD_FILTER}" = "vqsr" ]; then
        log_info "Applying VQSR"

        # VQSR for SNPs
        gatk VariantRecalibrator \
            -R "${GENOME_FASTA}" \
            -V "${JOINT_DIR}/cohort_genotyped.vcf.gz" \
            --resource:hapmap,known=false,training=true,truth=true,prior=15.0 "${HAPMAP_VCF:-}" \
            --resource:omni,known=false,training=true,truth=false,prior=12.0 "${OMNI_VCF:-}" \
            --resource:1000G,known=false,training=true,truth=false,prior=10.0 "${PHASE1_SNPS_VCF:-}" \
            --resource:dbsnp,known=true,training=false,truth=false,prior=2.0 "${DBSNP}" \
            -an QD -an MQ -an MQRankSum -an ReadPosRankSum -an FS -an SOR \
            -mode SNP \
            -O "${FILTER_DIR}/cohort_snps_recal.recal" \
            --tranches-file "${FILTER_DIR}/cohort_snps_recal.tranches"

        gatk ApplyVQSR \
            -R "${GENOME_FASTA}" \
            -V "${JOINT_DIR}/cohort_genotyped.vcf.gz" \
            --recal-file "${FILTER_DIR}/cohort_snps_recal.recal" \
            --tranches-file "${FILTER_DIR}/cohort_snps_recal.tranches" \
            --truth-sensitivity-filter-level 99.5 \
            -mode SNP \
            -O "${FILTER_DIR}/cohort_snps_vqsr.vcf.gz"

        # VQSR for INDELs
        gatk VariantRecalibrator \
            -R "${GENOME_FASTA}" \
            -V "${FILTER_DIR}/cohort_snps_vqsr.vcf.gz" \
            --resource:mills,known=false,training=true,truth=true,prior=12.0 "${KNOWN_INDELS}" \
            --resource:dbsnp,known=true,training=false,truth=false,prior=2.0 "${DBSNP}" \
            -an QD -an MQRankSum -an ReadPosRankSum -an FS -an SOR \
            -mode INDEL \
            --max-gaussians 4 \
            -O "${FILTER_DIR}/cohort_indels_recal.recal" \
            --tranches-file "${FILTER_DIR}/cohort_indels_recal.tranches"

        gatk ApplyVQSR \
            -R "${GENOME_FASTA}" \
            -V "${FILTER_DIR}/cohort_snps_vqsr.vcf.gz" \
            --recal-file "${FILTER_DIR}/cohort_indels_recal.recal" \
            --tranches-file "${FILTER_DIR}/cohort_indels_recal.tranches" \
            --truth-sensitivity-filter-level 99.0 \
            -mode INDEL \
            -O "${FILTER_DIR}/cohort_pass.vcf.gz"
    else
        log_error "Unknown filtering mode: ${VQSR_OR_HARD_FILTER}. Use 'hard' or 'vqsr'."
        exit 1
    fi

    log_info "Joint genotyping and filtering complete"
    log_info "Final VCF: ${FILTER_DIR}/cohort_pass.vcf.gz"

else
    log_error "Unknown MODE: ${MODE}. Use 'per_sample' or 'joint'."
    exit 1
fi
