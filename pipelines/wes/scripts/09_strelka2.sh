#!/usr/bin/env bash
#SBATCH --job-name=wes_strelka2
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "Strelka2 — ${SAMPLE_ID}"

OUTDIR="${OUTPUT_DIR}/09_strelka2/${SAMPLE_ID}"
BQSR_DIR="${OUTPUT_DIR}/05_bqsr/${SAMPLE_ID}"
MANTA_DIR="${OUTPUT_DIR}/10_manta/${SAMPLE_ID}"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_STRELKA2}"
safe_module_load "${MOD_SAMTOOLS}"
safe_module_load "${MOD_BCFTOOLS}"

INPUT_BAM="${BQSR_DIR}/${SAMPLE_ID}_recal.bam"
check_file_exists "${INPUT_BAM}"
check_file_exists "${GENOME_FASTA}"
check_file_exists "${INTERVALS_BED}"

THREADS="${SLURM_CPUS_PER_TASK:-${STRELKA2_CPUS}}"

# -------------------------------------------------------------------------
# Prepare call regions BED (must be bgzipped + tabixed for Strelka2)
# -------------------------------------------------------------------------
CALL_REGIONS_GZ="${OUTDIR}/exome_call_regions.bed.gz"
bgzip -c "${INTERVALS_BED}" > "${CALL_REGIONS_GZ}"
tabix -p bed "${CALL_REGIONS_GZ}"

# -------------------------------------------------------------------------
# Determine tumor/normal pairing
# -------------------------------------------------------------------------
GROUP=$(awk -F'\t' -v sid="${SAMPLE_ID}" '$1==sid {print $2}' "${SAMPLE_SHEET}")

# Check for Manta indel candidates (improves Strelka2 indel sensitivity)
INDEL_CANDIDATES=""
if [ -f "${MANTA_DIR}/results/variants/candidateSmallIndels.vcf.gz" ]; then
    INDEL_CANDIDATES="--indelCandidates ${MANTA_DIR}/results/variants/candidateSmallIndels.vcf.gz"
    log_info "Using Manta indel candidates for Strelka2"
fi

if [ "${GROUP}" = "tumor" ]; then
    # Somatic mode: tumor-normal
    NORMAL_ID=$(awk -F'\t' '$2=="normal" {print $1; exit}' "${SAMPLE_SHEET}")
    NORMAL_BAM="${OUTPUT_DIR}/05_bqsr/${NORMAL_ID}/${NORMAL_ID}_recal.bam"

    if [ -n "${NORMAL_ID}" ] && [ -f "${NORMAL_BAM}" ]; then
        log_info "Running Strelka2 in somatic mode: tumor=${SAMPLE_ID}, normal=${NORMAL_ID}"

        # Configure somatic workflow with exome call regions
        configureStrelkaSomaticWorkflow.py \
            --tumorBam "${INPUT_BAM}" \
            --normalBam "${NORMAL_BAM}" \
            --referenceFasta "${GENOME_FASTA}" \
            --callRegions "${CALL_REGIONS_GZ}" \
            --exome \
            ${INDEL_CANDIDATES} \
            --runDir "${OUTDIR}/strelka_run"

        # Execute workflow
        "${OUTDIR}/strelka_run/runWorkflow.py" \
            -m local \
            -j "${THREADS}"
    else
        log_warn "Normal BAM not found. Running Strelka2 in germline mode for ${SAMPLE_ID}."
        configureStrelkaGermlineWorkflow.py \
            --bam "${INPUT_BAM}" \
            --referenceFasta "${GENOME_FASTA}" \
            --callRegions "${CALL_REGIONS_GZ}" \
            --exome \
            ${INDEL_CANDIDATES} \
            --runDir "${OUTDIR}/strelka_run"

        "${OUTDIR}/strelka_run/runWorkflow.py" \
            -m local \
            -j "${THREADS}"
    fi
else
    # Germline mode with exome call regions
    log_info "Running Strelka2 in germline mode for ${SAMPLE_ID}"

    configureStrelkaGermlineWorkflow.py \
        --bam "${INPUT_BAM}" \
        --referenceFasta "${GENOME_FASTA}" \
        --callRegions "${CALL_REGIONS_GZ}" \
        --exome \
        ${INDEL_CANDIDATES} \
        --runDir "${OUTDIR}/strelka_run"

    "${OUTDIR}/strelka_run/runWorkflow.py" \
        -m local \
        -j "${THREADS}"
fi

# Link final VCFs to standard location
if [ -f "${OUTDIR}/strelka_run/results/variants/somatic.snvs.vcf.gz" ]; then
    ln -sf "${OUTDIR}/strelka_run/results/variants/somatic.snvs.vcf.gz" "${OUTDIR}/${SAMPLE_ID}_strelka2_snvs.vcf.gz"
    ln -sf "${OUTDIR}/strelka_run/results/variants/somatic.snvs.vcf.gz.tbi" "${OUTDIR}/${SAMPLE_ID}_strelka2_snvs.vcf.gz.tbi"
    ln -sf "${OUTDIR}/strelka_run/results/variants/somatic.indels.vcf.gz" "${OUTDIR}/${SAMPLE_ID}_strelka2_indels.vcf.gz"
    ln -sf "${OUTDIR}/strelka_run/results/variants/somatic.indels.vcf.gz.tbi" "${OUTDIR}/${SAMPLE_ID}_strelka2_indels.vcf.gz.tbi"
elif [ -f "${OUTDIR}/strelka_run/results/variants/variants.vcf.gz" ]; then
    ln -sf "${OUTDIR}/strelka_run/results/variants/variants.vcf.gz" "${OUTDIR}/${SAMPLE_ID}_strelka2_variants.vcf.gz"
    ln -sf "${OUTDIR}/strelka_run/results/variants/variants.vcf.gz.tbi" "${OUTDIR}/${SAMPLE_ID}_strelka2_variants.vcf.gz.tbi"
fi

log_info "Strelka2 complete for ${SAMPLE_ID}"
