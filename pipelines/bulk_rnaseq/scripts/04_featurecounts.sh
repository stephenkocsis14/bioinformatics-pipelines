#!/usr/bin/env bash
#SBATCH --job-name=bulk_featurecounts
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

log_step "featureCounts — All Samples"

OUTDIR="${OUTPUT_DIR}/04_featurecounts"
ALIGN_DIR="${OUTPUT_DIR}/03_aligned"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_SUBREAD}"

THREADS="${SLURM_CPUS_PER_TASK:-${FC_CPUS}}"

# Collect all BAMs
BAMS=()
SAMPLE_LIST="${OUTPUT_DIR}/sample_list.txt"
while IFS= read -r sample_id; do
    bam="${ALIGN_DIR}/${sample_id}/${sample_id}_Aligned.sortedByCoord.out.bam"
    check_file_exists "${bam}"
    BAMS+=("${bam}")
done < "${SAMPLE_LIST}"

# Determine PE flag
PE_FLAG=""
if [ "${SEQ_MODE}" = "PE" ]; then
    PE_FLAG="-p --countReadPairs"
fi

featureCounts \
    -T "${THREADS}" \
    -a "${GENOME_GTF}" \
    -g "${FC_ATTRIBUTE}" \
    -t "${FC_FEATURE}" \
    -s "${FC_STRAND}" \
    ${PE_FLAG} \
    -o "${OUTDIR}/counts_raw.txt" \
    "${BAMS[@]}"

# Create clean count matrix (remove header comment and metadata columns)
tail -n +2 "${OUTDIR}/counts_raw.txt" | cut -f1,7- > "${OUTDIR}/counts_matrix.txt"

# Simplify column headers (strip path, keep sample ID)
head -1 "${OUTDIR}/counts_matrix.txt" | \
    sed 's|[^\t]*/||g; s|_Aligned.sortedByCoord.out.bam||g' > "${OUTDIR}/counts_matrix_clean.txt"
tail -n +2 "${OUTDIR}/counts_matrix.txt" >> "${OUTDIR}/counts_matrix_clean.txt"

log_info "featureCounts complete: $(wc -l < "${OUTDIR}/counts_matrix_clean.txt") genes"
