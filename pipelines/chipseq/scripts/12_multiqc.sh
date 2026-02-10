#!/usr/bin/env bash
#SBATCH --job-name=chip_multiqc
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"

log_step "MultiQC Report"

OUTDIR="${OUTPUT_DIR}/12_multiqc"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_MULTIQC}"

multiqc \
    "${OUTPUT_DIR}" \
    -o "${OUTDIR}" \
    -n "chipseq_multiqc_report" \
    --force \
    --no-data-dir

log_info "MultiQC report generated: ${OUTDIR}/chipseq_multiqc_report.html"
