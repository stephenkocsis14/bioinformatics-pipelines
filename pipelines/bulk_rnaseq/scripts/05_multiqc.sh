#!/usr/bin/env bash
#SBATCH --job-name=bulk_multiqc
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"

log_step "MultiQC — Aggregate Reports"

OUTDIR="${OUTPUT_DIR}/05_multiqc"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_MULTIQC}"

multiqc "${OUTPUT_DIR}" \
    --outdir "${OUTDIR}" \
    --filename "multiqc_report" \
    --force \
    --no-data-dir

log_info "MultiQC report: ${OUTDIR}/multiqc_report.html"
