#!/usr/bin/env bash
#SBATCH --job-name=wes_delly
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
check_file_exists "${GENOME_FASTA}"

THREADS="${SLURM_CPUS_PER_TASK:-${DELLY_CPUS}}"

# -------------------------------------------------------------------------
# Determine tumor/normal pairing
# -------------------------------------------------------------------------
GROUP=$(awk -F'\t' -v sid="${SAMPLE_ID}" '$1==sid {print $2}' "${SAMPLE_SHEET}")

# -------------------------------------------------------------------------
# DELLY SV calling — call all SV types
# Note: DELLY does not have native exome interval restriction. SVs are
# called genome-wide and then filtered post-hoc to exome regions.
# -------------------------------------------------------------------------
SV_TYPES=("DEL" "DUP" "INV" "BND" "INS")

for SV_TYPE in "${SV_TYPES[@]}"; do
    log_info "Calling ${SV_TYPE} SVs for ${SAMPLE_ID}"

    if [ "${GROUP}" = "tumor" ]; then
        NORMAL_ID=$(awk -F'\t' '$2=="normal" {print $1; exit}' "${SAMPLE_SHEET}")
        NORMAL_BAM="${OUTPUT_DIR}/05_bqsr/${NORMAL_ID}/${NORMAL_ID}_recal.bam"

        if [ -n "${NORMAL_ID}" ] && [ -f "${NORMAL_BAM}" ]; then
            # Somatic SV calling
            delly call \
                -t "${SV_TYPE}" \
                -g "${GENOME_FASTA}" \
                -x "${BLACKLIST:-}" \
                -o "${OUTDIR}/${SAMPLE_ID}_${SV_TYPE}.bcf" \
                "${INPUT_BAM}" "${NORMAL_BAM}" || {
                    log_warn "DELLY ${SV_TYPE} calling failed (may indicate no SVs of this type)"
                    continue
                }

            # Create samples file for somatic filtering
            RGSM_TUMOR=$(awk -F'\t' -v sid="${SAMPLE_ID}" '$1==sid {print $4}' "${SAMPLE_SHEET}")
            RGSM_NORMAL=$(awk -F'\t' -v sid="${NORMAL_ID}" '$1==sid {print $4}' "${SAMPLE_SHEET}")
            RGSM_TUMOR="${RGSM_TUMOR:-${SAMPLE_ID}}"
            RGSM_NORMAL="${RGSM_NORMAL:-${NORMAL_ID}}"

            echo -e "${RGSM_TUMOR}\ttumor" > "${OUTDIR}/samples.tsv"
            echo -e "${RGSM_NORMAL}\tcontrol" >> "${OUTDIR}/samples.tsv"

            # Somatic filtering
            delly filter \
                -t "${SV_TYPE}" \
                -f somatic \
                -s "${OUTDIR}/samples.tsv" \
                -o "${OUTDIR}/${SAMPLE_ID}_${SV_TYPE}_somatic.bcf" \
                "${OUTDIR}/${SAMPLE_ID}_${SV_TYPE}.bcf" || {
                    log_warn "DELLY somatic filter for ${SV_TYPE} produced no results"
                    continue
                }
        else
            delly call \
                -t "${SV_TYPE}" \
                -g "${GENOME_FASTA}" \
                -x "${BLACKLIST:-}" \
                -o "${OUTDIR}/${SAMPLE_ID}_${SV_TYPE}.bcf" \
                "${INPUT_BAM}" || {
                    log_warn "DELLY ${SV_TYPE} calling failed"
                    continue
                }
        fi
    else
        # Germline SV calling
        delly call \
            -t "${SV_TYPE}" \
            -g "${GENOME_FASTA}" \
            -x "${BLACKLIST:-}" \
            -o "${OUTDIR}/${SAMPLE_ID}_${SV_TYPE}.bcf" \
            "${INPUT_BAM}" || {
                log_warn "DELLY ${SV_TYPE} calling failed"
                continue
            }
    fi
done

# -------------------------------------------------------------------------
# Merge all SV types and convert to VCF
# -------------------------------------------------------------------------
BCF_FILES=()
for SV_TYPE in "${SV_TYPES[@]}"; do
    if [ "${GROUP}" = "tumor" ] && [ -f "${OUTDIR}/${SAMPLE_ID}_${SV_TYPE}_somatic.bcf" ]; then
        BCF_FILES+=("${OUTDIR}/${SAMPLE_ID}_${SV_TYPE}_somatic.bcf")
    elif [ -f "${OUTDIR}/${SAMPLE_ID}_${SV_TYPE}.bcf" ]; then
        BCF_FILES+=("${OUTDIR}/${SAMPLE_ID}_${SV_TYPE}.bcf")
    fi
done

if [ ${#BCF_FILES[@]} -gt 0 ]; then
    # Convert individual BCFs to VCF
    for bcf in "${BCF_FILES[@]}"; do
        bcftools view "${bcf}" -O z -o "${bcf%.bcf}.vcf.gz"
        bcftools index -t "${bcf%.bcf}.vcf.gz"
    done

    # Concatenate all SV types
    VCF_FILES=()
    for bcf in "${BCF_FILES[@]}"; do
        VCF_FILES+=("${bcf%.bcf}.vcf.gz")
    done

    bcftools concat -a "${VCF_FILES[@]}" -O z -o "${OUTDIR}/${SAMPLE_ID}_delly_all_svs.vcf.gz"
    bcftools index -t "${OUTDIR}/${SAMPLE_ID}_delly_all_svs.vcf.gz"

    # Post-hoc filter to exome regions (DELLY does not natively support interval restriction)
    if [ -f "${INTERVALS_BED}" ]; then
        bcftools view \
            -R "${INTERVALS_BED}" \
            "${OUTDIR}/${SAMPLE_ID}_delly_all_svs.vcf.gz" \
            -O z -o "${OUTDIR}/${SAMPLE_ID}_delly_exome_svs.vcf.gz"
        bcftools index -t "${OUTDIR}/${SAMPLE_ID}_delly_exome_svs.vcf.gz"
        log_info "DELLY SVs filtered to exome regions"
    fi

    # Stats
    bcftools stats "${OUTDIR}/${SAMPLE_ID}_delly_all_svs.vcf.gz" > "${OUTDIR}/${SAMPLE_ID}_delly_stats.txt"
else
    log_warn "No DELLY BCF output files found for ${SAMPLE_ID}"
fi

log_info "DELLY SV calling complete for ${SAMPLE_ID}"
