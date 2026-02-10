#!/usr/bin/env bash
#SBATCH --job-name=atac_nucleosome
set -euo pipefail

# =============================================================================
# 06_nucleosome_positioning.sh — Fragment size-based nucleosome positioning
# Array job: one task per sample
# Separates paired-end fragments by insert size into:
#   - Nucleosome-free regions (NFR): < 150 bp
#   - Mono-nucleosomal:              150-300 bp
#   - Di-nucleosomal:                300-500 bp
#   - Tri-nucleosomal:               500-700 bp
# Usage: sbatch --array=1-N 06_nucleosome_positioning.sh <sample_list.txt>
# =============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "Nucleosome Positioning — ${SAMPLE_ID}"

OUTDIR="${OUTPUT_DIR}/06_nucleosome/${SAMPLE_ID}"
DEDUP_DIR="${OUTPUT_DIR}/04_dedup/${SAMPLE_ID}"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_SAMTOOLS}"

INPUT_BAM="${DEDUP_DIR}/${SAMPLE_ID}_dedup.bam"
check_file_exists "${INPUT_BAM}"

THREADS="${SLURM_CPUS_PER_TASK:-${NUC_CPUS}}"

if [ "${SEQ_MODE}" != "PE" ]; then
    log_warn "Nucleosome positioning requires paired-end data. Skipping ${SAMPLE_ID}."
    exit 0
fi

# ---------------------------------------------------------------------------
# Extract fragments by insert size using TLEN field (column 9 in SAM)
# Only process properly paired reads (-f 3) with positive TLEN (first mate)
# ---------------------------------------------------------------------------

# Nucleosome-free regions (NFR): TLEN < NFR_MAX_SIZE
log_info "Extracting NFR fragments (< ${NFR_MAX_SIZE} bp)..."
samtools view -@ "${THREADS}" -h -f 3 "${INPUT_BAM}" | \
    awk -v max="${NFR_MAX_SIZE}" 'BEGIN{OFS="\t"} /^@/ {print; next} {tlen=$9; if(tlen<0) tlen=-tlen; if(tlen>0 && tlen<max) print}' | \
    samtools view -@ "${THREADS}" -bS - | \
    samtools sort -@ "${THREADS}" -o "${OUTDIR}/${SAMPLE_ID}_nfr.bam"
samtools index -@ "${THREADS}" "${OUTDIR}/${SAMPLE_ID}_nfr.bam"

# Mono-nucleosomal: MONO_NUC_MIN <= TLEN <= MONO_NUC_MAX
log_info "Extracting mono-nucleosomal fragments (${MONO_NUC_MIN}-${MONO_NUC_MAX} bp)..."
samtools view -@ "${THREADS}" -h -f 3 "${INPUT_BAM}" | \
    awk -v min="${MONO_NUC_MIN}" -v max="${MONO_NUC_MAX}" \
        'BEGIN{OFS="\t"} /^@/ {print; next} {tlen=$9; if(tlen<0) tlen=-tlen; if(tlen>=min && tlen<=max) print}' | \
    samtools view -@ "${THREADS}" -bS - | \
    samtools sort -@ "${THREADS}" -o "${OUTDIR}/${SAMPLE_ID}_mono_nuc.bam"
samtools index -@ "${THREADS}" "${OUTDIR}/${SAMPLE_ID}_mono_nuc.bam"

# Di-nucleosomal: DI_NUC_MIN <= TLEN <= DI_NUC_MAX
log_info "Extracting di-nucleosomal fragments (${DI_NUC_MIN}-${DI_NUC_MAX} bp)..."
samtools view -@ "${THREADS}" -h -f 3 "${INPUT_BAM}" | \
    awk -v min="${DI_NUC_MIN}" -v max="${DI_NUC_MAX}" \
        'BEGIN{OFS="\t"} /^@/ {print; next} {tlen=$9; if(tlen<0) tlen=-tlen; if(tlen>=min && tlen<=max) print}' | \
    samtools view -@ "${THREADS}" -bS - | \
    samtools sort -@ "${THREADS}" -o "${OUTDIR}/${SAMPLE_ID}_di_nuc.bam"
samtools index -@ "${THREADS}" "${OUTDIR}/${SAMPLE_ID}_di_nuc.bam"

# Tri-nucleosomal: TRI_NUC_MIN <= TLEN <= TRI_NUC_MAX
log_info "Extracting tri-nucleosomal fragments (${TRI_NUC_MIN}-${TRI_NUC_MAX} bp)..."
samtools view -@ "${THREADS}" -h -f 3 "${INPUT_BAM}" | \
    awk -v min="${TRI_NUC_MIN}" -v max="${TRI_NUC_MAX}" \
        'BEGIN{OFS="\t"} /^@/ {print; next} {tlen=$9; if(tlen<0) tlen=-tlen; if(tlen>=min && tlen<=max) print}' | \
    samtools view -@ "${THREADS}" -bS - | \
    samtools sort -@ "${THREADS}" -o "${OUTDIR}/${SAMPLE_ID}_tri_nuc.bam"
samtools index -@ "${THREADS}" "${OUTDIR}/${SAMPLE_ID}_tri_nuc.bam"

# ---------------------------------------------------------------------------
# Report fragment counts per class
# ---------------------------------------------------------------------------
NFR_COUNT=$(samtools view -c "${OUTDIR}/${SAMPLE_ID}_nfr.bam")
MONO_COUNT=$(samtools view -c "${OUTDIR}/${SAMPLE_ID}_mono_nuc.bam")
DI_COUNT=$(samtools view -c "${OUTDIR}/${SAMPLE_ID}_di_nuc.bam")
TRI_COUNT=$(samtools view -c "${OUTDIR}/${SAMPLE_ID}_tri_nuc.bam")
TOTAL_COUNT=$(samtools view -c "${INPUT_BAM}")

{
    echo -e "class\tcount\tfraction"
    echo -e "NFR\t${NFR_COUNT}\t$(awk "BEGIN{printf \"%.4f\", ${NFR_COUNT}/${TOTAL_COUNT}}")"
    echo -e "mono_nucleosomal\t${MONO_COUNT}\t$(awk "BEGIN{printf \"%.4f\", ${MONO_COUNT}/${TOTAL_COUNT}}")"
    echo -e "di_nucleosomal\t${DI_COUNT}\t$(awk "BEGIN{printf \"%.4f\", ${DI_COUNT}/${TOTAL_COUNT}}")"
    echo -e "tri_nucleosomal\t${TRI_COUNT}\t$(awk "BEGIN{printf \"%.4f\", ${TRI_COUNT}/${TOTAL_COUNT}}")"
} > "${OUTDIR}/${SAMPLE_ID}_nucleosome_stats.tsv"

log_info "NFR: ${NFR_COUNT} reads, Mono: ${MONO_COUNT}, Di: ${DI_COUNT}, Tri: ${TRI_COUNT}"
log_info "Nucleosome positioning complete for ${SAMPLE_ID}"
