#!/usr/bin/env bash
#SBATCH --job-name=wgs_delly
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "DELLY SV Calling — ${SAMPLE_ID}"

OUTDIR="${OUTPUT_DIR}/11_delly/${SAMPLE_ID}"
BQSR_DIR="${OUTPUT_DIR}/05_bqsr/${SAMPLE_ID}"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_DELLY}"
safe_module_load "${MOD_BCFTOOLS}"

INPUT_BAM="${BQSR_DIR}/${SAMPLE_ID}_recal.bam"
check_file_exists "${INPUT_BAM}"

# Determine sample group from sample sheet
SAMPLE_GROUP=$(awk -F'\t' -v sid="${SAMPLE_ID}" '$1==sid {print $2}' "${SAMPLE_SHEET}")
SAMPLE_GROUP="${SAMPLE_GROUP:-tumor}"

# Look for matched normal for somatic SV filtering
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

# SV types to call
SV_TYPES=("DEL" "DUP" "INV" "TRA" "INS")

# Exclusion list (blacklist regions)
EXCLUDE_ARGS=""
if [ -n "${BLACKLIST:-}" ] && [ -f "${BLACKLIST}" ]; then
    EXCLUDE_ARGS="-x ${BLACKLIST}"
fi

# Call each SV type
for SV_TYPE in "${SV_TYPES[@]}"; do
    log_info "Calling ${SV_TYPE} for ${SAMPLE_ID}"

    if [ -n "${NORMAL_BAM}" ]; then
        # Somatic mode: call on tumor and normal together
        delly call \
            -t "${SV_TYPE}" \
            -g "${GENOME_FASTA}" \
            ${EXCLUDE_ARGS} \
            -o "${OUTDIR}/${SAMPLE_ID}_${SV_TYPE}_raw.bcf" \
            "${INPUT_BAM}" "${NORMAL_BAM}"

        # Create samples TSV for somatic filtering
        SAMPLES_TSV="${OUTDIR}/samples.tsv"
        TUMOR_RGSM=$(awk -F'\t' -v sid="${SAMPLE_ID}" '$1==sid {print $4}' "${SAMPLE_SHEET}")
        NORMAL_RGSM=$(awk -F'\t' -v sid="${NORMAL_ID}" '$1==sid {print $4}' "${SAMPLE_SHEET}")
        TUMOR_RGSM="${TUMOR_RGSM:-${SAMPLE_ID}}"
        NORMAL_RGSM="${NORMAL_RGSM:-${NORMAL_ID}}"
        printf '%s\ttumor\n%s\tcontrol\n' "${TUMOR_RGSM}" "${NORMAL_RGSM}" > "${SAMPLES_TSV}"

        # Somatic filtering
        delly filter \
            -t "${SV_TYPE}" \
            -f somatic \
            -s "${SAMPLES_TSV}" \
            -o "${OUTDIR}/${SAMPLE_ID}_${SV_TYPE}_somatic.bcf" \
            "${OUTDIR}/${SAMPLE_ID}_${SV_TYPE}_raw.bcf"

        # Convert to VCF
        bcftools view "${OUTDIR}/${SAMPLE_ID}_${SV_TYPE}_somatic.bcf" | \
            bgzip > "${OUTDIR}/${SAMPLE_ID}_${SV_TYPE}_somatic.vcf.gz"
        tabix -p vcf "${OUTDIR}/${SAMPLE_ID}_${SV_TYPE}_somatic.vcf.gz"
    else
        # Germline mode: call on single sample
        delly call \
            -t "${SV_TYPE}" \
            -g "${GENOME_FASTA}" \
            ${EXCLUDE_ARGS} \
            -o "${OUTDIR}/${SAMPLE_ID}_${SV_TYPE}_raw.bcf" \
            "${INPUT_BAM}"

        # Germline filtering
        delly filter \
            -t "${SV_TYPE}" \
            -f germline \
            -o "${OUTDIR}/${SAMPLE_ID}_${SV_TYPE}_germline.bcf" \
            "${OUTDIR}/${SAMPLE_ID}_${SV_TYPE}_raw.bcf"

        # Convert to VCF
        bcftools view "${OUTDIR}/${SAMPLE_ID}_${SV_TYPE}_germline.bcf" | \
            bgzip > "${OUTDIR}/${SAMPLE_ID}_${SV_TYPE}_germline.vcf.gz"
        tabix -p vcf "${OUTDIR}/${SAMPLE_ID}_${SV_TYPE}_germline.vcf.gz"
    fi
done

# Merge all SV types into a single VCF
log_info "Merging all SV types for ${SAMPLE_ID}"
MERGE_INPUTS=()
if [ -n "${NORMAL_BAM}" ]; then
    SUFFIX="somatic"
else
    SUFFIX="germline"
fi

for SV_TYPE in "${SV_TYPES[@]}"; do
    VCF="${OUTDIR}/${SAMPLE_ID}_${SV_TYPE}_${SUFFIX}.vcf.gz"
    if [ -f "${VCF}" ]; then
        MERGE_INPUTS+=("${VCF}")
    fi
done

if [ ${#MERGE_INPUTS[@]} -gt 0 ]; then
    bcftools concat -a -O z \
        -o "${OUTDIR}/${SAMPLE_ID}_delly_${SUFFIX}_all.vcf.gz" \
        "${MERGE_INPUTS[@]}"
    tabix -p vcf "${OUTDIR}/${SAMPLE_ID}_delly_${SUFFIX}_all.vcf.gz"

    # Stats on merged file
    bcftools stats "${OUTDIR}/${SAMPLE_ID}_delly_${SUFFIX}_all.vcf.gz" \
        > "${OUTDIR}/${SAMPLE_ID}_delly_${SUFFIX}_stats.txt"

    log_info "Merged SVs: ${OUTDIR}/${SAMPLE_ID}_delly_${SUFFIX}_all.vcf.gz"
fi

log_info "DELLY SV calling complete for ${SAMPLE_ID}"
