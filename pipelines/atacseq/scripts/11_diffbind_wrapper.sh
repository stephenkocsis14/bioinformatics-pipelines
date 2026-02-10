#!/usr/bin/env bash
#SBATCH --job-name=atac_diffbind
set -euo pipefail

# =============================================================================
# 11_diffbind_wrapper.sh — SLURM wrapper for DiffBind R script
# Single job: runs DiffBind differential accessibility analysis
# Usage: sbatch 11_diffbind_wrapper.sh
# =============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"

log_step "DiffBind — Differential Accessibility"

safe_module_load "${MOD_R}"

CONFIG_PATH="${SCRIPT_DIR}/../config.sh"
check_file_exists "${CONFIG_PATH}"
check_file_exists "${SCRIPT_DIR}/11_diffbind.R"

Rscript "${SCRIPT_DIR}/11_diffbind.R" "${CONFIG_PATH}"

log_info "DiffBind analysis complete"
