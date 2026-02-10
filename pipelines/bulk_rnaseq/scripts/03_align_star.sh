#!/usr/bin/env bash
#SBATCH --job-name=bulk_star
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "STAR Alignment — ${SAMPLE_ID}"

OUTDIR="${OUTPUT_DIR}/03_aligned/${SAMPLE_ID}"
TRIM_DIR="${OUTPUT_DIR}/02_trimmed/${SAMPLE_ID}"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_STAR}"
safe_module_load "${MOD_SAMTOOLS}"

THREADS="${SLURM_CPUS_PER_TASK:-${ALIGN_CPUS}}"

# Determine input FASTQs (trimmed)
if [ "${SEQ_MODE}" = "PE" ]; then
    READ_FILES="${TRIM_DIR}/${SAMPLE_ID}_R1_trimmed.fastq.gz ${TRIM_DIR}/${SAMPLE_ID}_R2_trimmed.fastq.gz"
else
    READ_FILES="${TRIM_DIR}/${SAMPLE_ID}_trimmed.fastq.gz"
fi

STAR --runThreadN "${THREADS}" \
    --genomeDir "${STAR_INDEX}" \
    --readFilesIn ${READ_FILES} \
    --readFilesCommand zcat \
    --outSAMtype ${STAR_OUTSAMTYPE} \
    --quantMode ${STAR_QUANT_MODE} \
    --twopassMode "${STAR_TWO_PASS}" \
    --outFileNamePrefix "${OUTDIR}/${SAMPLE_ID}_" \
    --outSAMattributes NH HI AS NM MD \
    --outSAMunmapped Within KeepPairs

# Index the BAM
samtools index -@ "${THREADS}" "${OUTDIR}/${SAMPLE_ID}_Aligned.sortedByCoord.out.bam"

# Generate alignment stats
samtools flagstat "${OUTDIR}/${SAMPLE_ID}_Aligned.sortedByCoord.out.bam" > "${OUTDIR}/${SAMPLE_ID}_flagstat.txt"
samtools idxstats "${OUTDIR}/${SAMPLE_ID}_Aligned.sortedByCoord.out.bam" > "${OUTDIR}/${SAMPLE_ID}_idxstats.txt"

log_info "STAR alignment complete for ${SAMPLE_ID}"
