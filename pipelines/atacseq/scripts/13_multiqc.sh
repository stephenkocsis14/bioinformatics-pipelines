#!/usr/bin/env bash
#SBATCH --job-name=atac_multiqc
set -euo pipefail

# =============================================================================
# 13_multiqc.sh — Aggregate all QC reports with MultiQC
# Single job: scans output directory for all recognized QC tool outputs
# Usage: sbatch 13_multiqc.sh
# =============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"

log_step "MultiQC — Aggregate Reports"

OUTDIR="${OUTPUT_DIR}/13_multiqc"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_MULTIQC}"

multiqc "${OUTPUT_DIR}" \
    --outdir "${OUTDIR}" \
    --filename "multiqc_report" \
    --force \
    --no-data-dir \
    --title "ATAC-seq Pipeline QC Report — ${PROJECT_NAME}"

log_info "MultiQC report: ${OUTDIR}/multiqc_report.html"
