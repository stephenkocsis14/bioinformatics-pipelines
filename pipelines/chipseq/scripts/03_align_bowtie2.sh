#!/usr/bin/env bash
#SBATCH --job-name=chip_bowtie2
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "Bowtie2 Alignment — ${SAMPLE_ID}"

OUTDIR="${OUTPUT_DIR}/03_aligned/${SAMPLE_ID}"
TRIM_DIR="${OUTPUT_DIR}/02_trimmed/${SAMPLE_ID}"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_BOWTIE2}"
safe_module_load "${MOD_SAMTOOLS}"
safe_module_load "${MOD_BEDTOOLS}"

THREADS="${SLURM_CPUS_PER_TASK:-${ALIGN_CPUS}}"

# Align
if [ "${SEQ_MODE}" = "PE" ]; then
    bowtie2 -p "${THREADS}" --very-sensitive -X 500 \
        -x "${BOWTIE2_INDEX}" \
        -1 "${TRIM_DIR}/${SAMPLE_ID}_R1_trimmed.fastq.gz" \
        -2 "${TRIM_DIR}/${SAMPLE_ID}_R2_trimmed.fastq.gz" \
        2> "${OUTDIR}/${SAMPLE_ID}_bowtie2.log" | \
    samtools view -@ "${THREADS}" -bS -q "${BOWTIE2_MAPQ_FILTER}" -f 2 - | \
    samtools sort -@ "${THREADS}" -o "${OUTDIR}/${SAMPLE_ID}_sorted.bam"
else
    bowtie2 -p "${THREADS}" --very-sensitive \
        -x "${BOWTIE2_INDEX}" \
        -U "${TRIM_DIR}/${SAMPLE_ID}_trimmed.fastq.gz" \
        2> "${OUTDIR}/${SAMPLE_ID}_bowtie2.log" | \
    samtools view -@ "${THREADS}" -bS -q "${BOWTIE2_MAPQ_FILTER}" - | \
    samtools sort -@ "${THREADS}" -o "${OUTDIR}/${SAMPLE_ID}_sorted.bam"
fi

# Remove blacklist regions
if [ -f "${BLACKLIST}" ]; then
    bedtools intersect -v -abam "${OUTDIR}/${SAMPLE_ID}_sorted.bam" -b "${BLACKLIST}" > \
        "${OUTDIR}/${SAMPLE_ID}_filtered.bam"
    mv "${OUTDIR}/${SAMPLE_ID}_filtered.bam" "${OUTDIR}/${SAMPLE_ID}_sorted.bam"
fi

samtools index -@ "${THREADS}" "${OUTDIR}/${SAMPLE_ID}_sorted.bam"
samtools flagstat "${OUTDIR}/${SAMPLE_ID}_sorted.bam" > "${OUTDIR}/${SAMPLE_ID}_flagstat.txt"
samtools idxstats "${OUTDIR}/${SAMPLE_ID}_sorted.bam" > "${OUTDIR}/${SAMPLE_ID}_idxstats.txt"

log_info "Bowtie2 alignment complete for ${SAMPLE_ID}"
