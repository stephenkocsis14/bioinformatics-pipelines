#!/usr/bin/env bash
#SBATCH --job-name=sc_velocyto
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "velocyto — ${SAMPLE_ID}"

OUTDIR="${OUTPUT_DIR}/02_velocyto/${SAMPLE_ID}"
CR_DIR="${OUTPUT_DIR}/01_cellranger/${SAMPLE_ID}/outs"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_VELOCYTO}"
safe_module_load "${MOD_SAMTOOLS}"

check_dir_exists "${CR_DIR}"

velocyto run10x \
    "${OUTPUT_DIR}/01_cellranger/${SAMPLE_ID}" \
    "${GENOME_GTF}" \
    -o "${OUTDIR}"

log_info "velocyto complete for ${SAMPLE_ID}"
