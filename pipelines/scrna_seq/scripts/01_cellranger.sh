#!/usr/bin/env bash
#SBATCH --job-name=sc_cellranger
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "Cell Ranger count — ${SAMPLE_ID}"

OUTDIR="${OUTPUT_DIR}/01_cellranger"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_CELLRANGER}"

cd "${OUTDIR}"

INTRONS_FLAG=""
[ "${CELLRANGER_INCLUDE_INTRONS}" = "true" ] && INTRONS_FLAG="--include-introns true"

cellranger count \
    --id="${SAMPLE_ID}" \
    --transcriptome="${CELLRANGER_REF}" \
    --fastqs="${FASTQ_DIR}/${SAMPLE_ID}" \
    --sample="${SAMPLE_ID}" \
    --chemistry="${CELLRANGER_CHEMISTRY}" \
    --expect-cells="${CELLRANGER_EXPECT_CELLS}" \
    --localcores="${SLURM_CPUS_PER_TASK:-${CELLRANGER_CPUS}}" \
    --localmem=$(echo "${CELLRANGER_MEM}" | sed 's/G//') \
    ${INTRONS_FLAG}

log_info "Cell Ranger count complete for ${SAMPLE_ID}"
