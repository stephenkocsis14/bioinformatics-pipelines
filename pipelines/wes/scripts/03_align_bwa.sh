#!/usr/bin/env bash
#SBATCH --job-name=wes_bwa
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "BWA-MEM Alignment — ${SAMPLE_ID}"

OUTDIR="${OUTPUT_DIR}/03_aligned/${SAMPLE_ID}"
TRIM_DIR="${OUTPUT_DIR}/02_trimmed/${SAMPLE_ID}"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_BWA}"
safe_module_load "${MOD_SAMTOOLS}"

THREADS="${SLURM_CPUS_PER_TASK:-${ALIGN_CPUS}}"

# Get read group info from sample sheet
RGID=$(awk -F'\t' -v sid="${SAMPLE_ID}" '$1==sid {print $3}' "${SAMPLE_SHEET}")
RGSM=$(awk -F'\t' -v sid="${SAMPLE_ID}" '$1==sid {print $4}' "${SAMPLE_SHEET}")
RGPL=$(awk -F'\t' -v sid="${SAMPLE_ID}" '$1==sid {print $5}' "${SAMPLE_SHEET}")
RGLB=$(awk -F'\t' -v sid="${SAMPLE_ID}" '$1==sid {print $6}' "${SAMPLE_SHEET}")
RGPU=$(awk -F'\t' -v sid="${SAMPLE_ID}" '$1==sid {print $7}' "${SAMPLE_SHEET}")

# Defaults if not in sample sheet
RGID="${RGID:-${SAMPLE_ID}}"
RGSM="${RGSM:-${SAMPLE_ID}}"
RGPL="${RGPL:-ILLUMINA}"
RGLB="${RGLB:-lib1}"
RGPU="${RGPU:-unit1}"

RG_STRING="@RG\\tID:${RGID}\\tSM:${RGSM}\\tPL:${RGPL}\\tLB:${RGLB}\\tPU:${RGPU}"

# Note: BWA alignment does not use exome interval restriction — the full
# reference is needed for proper mapping. Interval restriction is applied
# in downstream GATK steps.

if [ "${SEQ_MODE}" = "PE" ]; then
    bwa mem -t "${THREADS}" -R "${RG_STRING}" -M \
        "${BWA_INDEX}" \
        "${TRIM_DIR}/${SAMPLE_ID}_R1_trimmed.fastq.gz" \
        "${TRIM_DIR}/${SAMPLE_ID}_R2_trimmed.fastq.gz" | \
    samtools sort -@ "${THREADS}" -m "${BWA_SORT_MEM}" -o "${OUTDIR}/${SAMPLE_ID}_sorted.bam"
else
    bwa mem -t "${THREADS}" -R "${RG_STRING}" -M \
        "${BWA_INDEX}" \
        "${TRIM_DIR}/${SAMPLE_ID}_trimmed.fastq.gz" | \
    samtools sort -@ "${THREADS}" -m "${BWA_SORT_MEM}" -o "${OUTDIR}/${SAMPLE_ID}_sorted.bam"
fi

samtools index -@ "${THREADS}" "${OUTDIR}/${SAMPLE_ID}_sorted.bam"
samtools flagstat "${OUTDIR}/${SAMPLE_ID}_sorted.bam" > "${OUTDIR}/${SAMPLE_ID}_flagstat.txt"
samtools idxstats "${OUTDIR}/${SAMPLE_ID}_sorted.bam" > "${OUTDIR}/${SAMPLE_ID}_idxstats.txt"

log_info "BWA-MEM alignment complete for ${SAMPLE_ID}"
