#!/usr/bin/env bash
#SBATCH --job-name=wes_haplotypecaller
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "GATK HaplotypeCaller — ${SAMPLE_ID}"

OUTDIR="${OUTPUT_DIR}/06_haplotypecaller/${SAMPLE_ID}"
BQSR_DIR="${OUTPUT_DIR}/05_bqsr/${SAMPLE_ID}"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_GATK}"

INPUT_BAM="${BQSR_DIR}/${SAMPLE_ID}_recal.bam"
check_file_exists "${INPUT_BAM}"
check_file_exists "${GENOME_FASTA}"
check_file_exists "${INTERVALS_BED}"

THREADS="${SLURM_CPUS_PER_TASK:-${HC_CPUS}}"

# -------------------------------------------------------------------------
# Step 1: Per-sample HaplotypeCaller in GVCF mode — restricted to exome
# -------------------------------------------------------------------------
gatk HaplotypeCaller \
    -I "${INPUT_BAM}" \
    -R "${GENOME_FASTA}" \
    -L "${INTERVALS_BED}" \
    --interval-padding "${INTERVAL_PADDING}" \
    -ERC "${HAPLOTYPECALLER_ERC}" \
    --native-pair-hmm-threads "${THREADS}" \
    -O "${OUTDIR}/${SAMPLE_ID}.g.vcf.gz"

# -------------------------------------------------------------------------
# Step 2: GenotypeGVCFs (single-sample for now) — restricted to exome
# For cohort joint genotyping, use GenomicsDBImport + GenotypeGVCFs
# -------------------------------------------------------------------------
gatk GenotypeGVCFs \
    -R "${GENOME_FASTA}" \
    -V "${OUTDIR}/${SAMPLE_ID}.g.vcf.gz" \
    -L "${INTERVALS_BED}" \
    --interval-padding "${INTERVAL_PADDING}" \
    -O "${OUTDIR}/${SAMPLE_ID}_genotyped.vcf.gz"

# -------------------------------------------------------------------------
# Step 3: Variant filtration (VQSR or hard filtering) — restricted to exome
# -------------------------------------------------------------------------
if [ "${VQSR_OR_HARD_FILTER}" = "vqsr" ]; then
    log_info "Applying VQSR (not recommended for small exome cohorts — consider hard filtering)"

    # SNP VQSR
    gatk VariantRecalibrator \
        -V "${OUTDIR}/${SAMPLE_ID}_genotyped.vcf.gz" \
        -R "${GENOME_FASTA}" \
        -L "${INTERVALS_BED}" \
        --interval-padding "${INTERVAL_PADDING}" \
        --resource:hapmap,known=false,training=true,truth=true,prior=15.0 "${HAPMAP:-}" \
        --resource:omni,known=false,training=true,truth=false,prior=12.0 "${OMNI:-}" \
        --resource:1000G,known=false,training=true,truth=false,prior=10.0 "${PHASE1_SNPS:-}" \
        --resource:dbsnp,known=true,training=false,truth=false,prior=2.0 "${DBSNP}" \
        -an QD -an MQ -an MQRankSum -an ReadPosRankSum -an FS -an SOR \
        -mode SNP \
        -O "${OUTDIR}/${SAMPLE_ID}_snp_recal" \
        --tranches-file "${OUTDIR}/${SAMPLE_ID}_snp_tranches"

    gatk ApplyVQSR \
        -V "${OUTDIR}/${SAMPLE_ID}_genotyped.vcf.gz" \
        -R "${GENOME_FASTA}" \
        -L "${INTERVALS_BED}" \
        --interval-padding "${INTERVAL_PADDING}" \
        --recal-file "${OUTDIR}/${SAMPLE_ID}_snp_recal" \
        --tranches-file "${OUTDIR}/${SAMPLE_ID}_snp_tranches" \
        -mode SNP \
        --truth-sensitivity-filter-level 99.5 \
        -O "${OUTDIR}/${SAMPLE_ID}_snp_vqsr.vcf.gz"

    # Indel VQSR
    gatk VariantRecalibrator \
        -V "${OUTDIR}/${SAMPLE_ID}_snp_vqsr.vcf.gz" \
        -R "${GENOME_FASTA}" \
        -L "${INTERVALS_BED}" \
        --interval-padding "${INTERVAL_PADDING}" \
        --resource:mills,known=false,training=true,truth=true,prior=12.0 "${KNOWN_INDELS}" \
        --resource:dbsnp,known=true,training=false,truth=false,prior=2.0 "${DBSNP}" \
        -an QD -an MQRankSum -an ReadPosRankSum -an FS -an SOR \
        -mode INDEL \
        --max-gaussians 4 \
        -O "${OUTDIR}/${SAMPLE_ID}_indel_recal" \
        --tranches-file "${OUTDIR}/${SAMPLE_ID}_indel_tranches"

    gatk ApplyVQSR \
        -V "${OUTDIR}/${SAMPLE_ID}_snp_vqsr.vcf.gz" \
        -R "${GENOME_FASTA}" \
        -L "${INTERVALS_BED}" \
        --interval-padding "${INTERVAL_PADDING}" \
        --recal-file "${OUTDIR}/${SAMPLE_ID}_indel_recal" \
        --tranches-file "${OUTDIR}/${SAMPLE_ID}_indel_tranches" \
        -mode INDEL \
        --truth-sensitivity-filter-level 99.0 \
        -O "${OUTDIR}/${SAMPLE_ID}_filtered.vcf.gz"

else
    log_info "Applying hard filters (recommended for WES / small cohorts)"

    # Extract SNPs
    gatk SelectVariants \
        -V "${OUTDIR}/${SAMPLE_ID}_genotyped.vcf.gz" \
        -R "${GENOME_FASTA}" \
        -L "${INTERVALS_BED}" \
        --interval-padding "${INTERVAL_PADDING}" \
        --select-type-to-include SNP \
        -O "${OUTDIR}/${SAMPLE_ID}_snps_raw.vcf.gz"

    # Filter SNPs
    gatk VariantFiltration \
        -V "${OUTDIR}/${SAMPLE_ID}_snps_raw.vcf.gz" \
        -R "${GENOME_FASTA}" \
        -L "${INTERVALS_BED}" \
        --interval-padding "${INTERVAL_PADDING}" \
        --filter-expression "${HARD_FILTER_SNP}" \
        --filter-name "SNP_HARD_FILTER" \
        -O "${OUTDIR}/${SAMPLE_ID}_snps_filtered.vcf.gz"

    # Extract Indels
    gatk SelectVariants \
        -V "${OUTDIR}/${SAMPLE_ID}_genotyped.vcf.gz" \
        -R "${GENOME_FASTA}" \
        -L "${INTERVALS_BED}" \
        --interval-padding "${INTERVAL_PADDING}" \
        --select-type-to-include INDEL \
        -O "${OUTDIR}/${SAMPLE_ID}_indels_raw.vcf.gz"

    # Filter Indels
    gatk VariantFiltration \
        -V "${OUTDIR}/${SAMPLE_ID}_indels_raw.vcf.gz" \
        -R "${GENOME_FASTA}" \
        -L "${INTERVALS_BED}" \
        --interval-padding "${INTERVAL_PADDING}" \
        --filter-expression "${HARD_FILTER_INDEL}" \
        --filter-name "INDEL_HARD_FILTER" \
        -O "${OUTDIR}/${SAMPLE_ID}_indels_filtered.vcf.gz"

    # Merge filtered SNPs and Indels
    gatk MergeVcfs \
        -I "${OUTDIR}/${SAMPLE_ID}_snps_filtered.vcf.gz" \
        -I "${OUTDIR}/${SAMPLE_ID}_indels_filtered.vcf.gz" \
        -O "${OUTDIR}/${SAMPLE_ID}_filtered.vcf.gz"
fi

# Count variants
log_info "Variant counts for ${SAMPLE_ID}:"
gatk CountVariants -V "${OUTDIR}/${SAMPLE_ID}_filtered.vcf.gz" || true

log_info "HaplotypeCaller pipeline complete for ${SAMPLE_ID}"
