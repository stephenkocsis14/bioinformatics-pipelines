#!/usr/bin/env bash
#SBATCH --job-name=chip_diffbind
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"

log_step "DiffBind Differential Binding Analysis"

OUTDIR="${OUTPUT_DIR}/10_diffbind"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_R}"

CONFIG_PATH="${SCRIPT_DIR}/../config.sh"
check_file_exists "${CONFIG_PATH}"

log_info "Running DiffBind R script"
Rscript "${SCRIPT_DIR}/10_diffbind.R" "${CONFIG_PATH}"

log_info "DiffBind analysis complete. Output: ${OUTDIR}"
