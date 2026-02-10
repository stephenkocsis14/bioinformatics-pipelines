#!/usr/bin/env bash
#SBATCH --job-name=wes_manta
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "Manta SV Calling — ${SAMPLE_ID}"

OUTDIR="${OUTPUT_DIR}/10_manta/${SAMPLE_ID}"
BQSR_DIR="${OUTPUT_DIR}/05_bqsr/${SAMPLE_ID}"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_MANTA}"
safe_module_load "${MOD_SAMTOOLS}"

INPUT_BAM="${BQSR_DIR}/${SAMPLE_ID}_recal.bam"
check_file_exists "${INPUT_BAM}"
check_file_exists "${GENOME_FASTA}"
check_file_exists "${INTERVALS_BED}"

THREADS="${SLURM_CPUS_PER_TASK:-${MANTA_CPUS}}"

# -------------------------------------------------------------------------
# Prepare call regions BED (must be bgzipped + tabixed for Manta)
# -------------------------------------------------------------------------
CALL_REGIONS_GZ="${OUTDIR}/exome_call_regions.bed.gz"
bgzip -c "${INTERVALS_BED}" > "${CALL_REGIONS_GZ}"
tabix -p bed "${CALL_REGIONS_GZ}"

# -------------------------------------------------------------------------
# Determine tumor/normal pairing
# -------------------------------------------------------------------------
GROUP=$(awk -F'\t' -v sid="${SAMPLE_ID}" '$1==sid {print $2}' "${SAMPLE_SHEET}")

if [ "${GROUP}" = "tumor" ]; then
    # Somatic mode
    NORMAL_ID=$(awk -F'\t' '$2=="normal" {print $1; exit}' "${SAMPLE_SHEET}")
    NORMAL_BAM="${OUTPUT_DIR}/05_bqsr/${NORMAL_ID}/${NORMAL_ID}_recal.bam"

    if [ -n "${NORMAL_ID}" ] && [ -f "${NORMAL_BAM}" ]; then
        log_info "Running Manta in somatic mode: tumor=${SAMPLE_ID}, normal=${NORMAL_ID}"

        configManta.py \
            --tumorBam "${INPUT_BAM}" \
            --normalBam "${NORMAL_BAM}" \
            --referenceFasta "${GENOME_FASTA}" \
            --callRegions "${CALL_REGIONS_GZ}" \
            --exome \
            --runDir "${OUTDIR}/manta_run"
    else
        log_warn "Normal BAM not found. Running Manta in tumor-only mode."
        configManta.py \
            --tumorBam "${INPUT_BAM}" \
            --referenceFasta "${GENOME_FASTA}" \
            --callRegions "${CALL_REGIONS_GZ}" \
            --exome \
            --runDir "${OUTDIR}/manta_run"
    fi
else
    # Germline mode with exome call regions
    log_info "Running Manta in germline mode for ${SAMPLE_ID}"

    configManta.py \
        --bam "${INPUT_BAM}" \
        --referenceFasta "${GENOME_FASTA}" \
        --callRegions "${CALL_REGIONS_GZ}" \
        --exome \
        --runDir "${OUTDIR}/manta_run"
fi

# Execute Manta workflow
"${OUTDIR}/manta_run/runWorkflow.py" \
    -m local \
    -j "${THREADS}"

# Link final VCFs to standard location
for vcf in "${OUTDIR}/manta_run/results/variants/"*.vcf.gz; do
    [ -f "${vcf}" ] || continue
    vcf_name=$(basename "${vcf}")
    ln -sf "${vcf}" "${OUTDIR}/${SAMPLE_ID}_manta_${vcf_name}"
    [ -f "${vcf}.tbi" ] && ln -sf "${vcf}.tbi" "${OUTDIR}/${SAMPLE_ID}_manta_${vcf_name}.tbi"
done

log_info "Manta SV calling complete for ${SAMPLE_ID}"
