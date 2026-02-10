#!/usr/bin/env bash
# =============================================================================
# run_all.sh — ChIP-seq Pipeline Orchestrator
# Submits all pipeline steps as SLURM jobs with proper dependencies.
# Usage: bash scripts/run_all.sh
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
source "${LIB_DIR}/slurm_utils.sh"

log_step "ChIP-seq Pipeline — Submitting all jobs"

# -------------------------------------------------------------------------
# Setup
# -------------------------------------------------------------------------
setup_output_dirs "${OUTPUT_DIR}" "${LOG_DIR}"

# Generate sample lists
SAMPLE_LIST="${OUTPUT_DIR}/sample_list.txt"
N_SAMPLES=$(generate_sample_list "${FASTQ_DIR}" "${SAMPLE_LIST}")
log_info "Total samples: ${N_SAMPLES}"

# Generate IP-only sample list for peak-calling array jobs
IP_SAMPLE_LIST="${OUTPUT_DIR}/ip_sample_list.txt"
awk -F'\t' '$3=="IP" && NR>1 {print $1}' "${SAMPLE_SHEET}" > "${IP_SAMPLE_LIST}"
N_IP_SAMPLES=$(wc -l < "${IP_SAMPLE_LIST}" | tr -d ' ')
log_info "IP samples: ${N_IP_SAMPLES}"

if [ "${N_IP_SAMPLES}" -eq 0 ]; then
    log_error "No IP samples found in sample sheet. Cannot proceed."
    exit 1
fi

# -------------------------------------------------------------------------
# Step 1: FastQC
# -------------------------------------------------------------------------
log_info "Submitting Step 1: FastQC"
JOB_FASTQC=$(submit_array_job \
    "${SCRIPT_DIR}/01_fastqc.sh" \
    "${N_SAMPLES}" \
    "${FASTQC_CPUS}" \
    "${FASTQC_MEM}" \
    "${FASTQC_TIME}" \
    "" \
    "${SAMPLE_LIST}")

# -------------------------------------------------------------------------
# Step 2: Trimmomatic
# -------------------------------------------------------------------------
log_info "Submitting Step 2: Trimmomatic"
JOB_TRIM=$(submit_array_job \
    "${SCRIPT_DIR}/02_trim.sh" \
    "${N_SAMPLES}" \
    "${TRIM_CPUS}" \
    "${TRIM_MEM}" \
    "${TRIM_TIME}" \
    "${JOB_FASTQC}" \
    "${SAMPLE_LIST}")

# -------------------------------------------------------------------------
# Step 3: Bowtie2 Alignment
# -------------------------------------------------------------------------
log_info "Submitting Step 3: Bowtie2 Alignment"
JOB_ALIGN=$(submit_array_job \
    "${SCRIPT_DIR}/03_align_bowtie2.sh" \
    "${N_SAMPLES}" \
    "${ALIGN_CPUS}" \
    "${ALIGN_MEM}" \
    "${ALIGN_TIME}" \
    "${JOB_TRIM}" \
    "${SAMPLE_LIST}")

# -------------------------------------------------------------------------
# Step 4: Picard Deduplication
# -------------------------------------------------------------------------
log_info "Submitting Step 4: Picard Deduplication"
JOB_DEDUP=$(submit_array_job \
    "${SCRIPT_DIR}/04_dedup_picard.sh" \
    "${N_SAMPLES}" \
    "${DEDUP_CPUS}" \
    "${DEDUP_MEM}" \
    "${DEDUP_TIME}" \
    "${JOB_ALIGN}" \
    "${SAMPLE_LIST}")

# -------------------------------------------------------------------------
# Step 5: MACS2 Peak Calling (IP samples only)
# -------------------------------------------------------------------------
log_info "Submitting Step 5: MACS2 Peak Calling"
JOB_MACS2=$(submit_array_job \
    "${SCRIPT_DIR}/05_peaks_macs2.sh" \
    "${N_IP_SAMPLES}" \
    "${PEAKS_CPUS}" \
    "${PEAKS_MEM}" \
    "${PEAKS_TIME}" \
    "${JOB_DEDUP}" \
    "${IP_SAMPLE_LIST}")

# -------------------------------------------------------------------------
# Step 6: HOMER Peak Calling (IP samples only)
# -------------------------------------------------------------------------
log_info "Submitting Step 6: HOMER Peak Calling"
JOB_HOMER_PEAKS=$(submit_array_job \
    "${SCRIPT_DIR}/06_peaks_homer.sh" \
    "${N_IP_SAMPLES}" \
    "${PEAKS_CPUS}" \
    "${PEAKS_MEM}" \
    "${PEAKS_TIME}" \
    "${JOB_DEDUP}" \
    "${IP_SAMPLE_LIST}")

# -------------------------------------------------------------------------
# Step 7: HOMER Motif Analysis (depends on MACS2 peaks)
# -------------------------------------------------------------------------
log_info "Submitting Step 7: HOMER Motif Analysis"
JOB_MOTIF_HOMER=$(submit_single_job \
    "${SCRIPT_DIR}/07_motif_homer.sh" \
    "${MOTIF_CPUS}" \
    "${MOTIF_MEM}" \
    "${MOTIF_TIME}" \
    "${JOB_MACS2}")

# -------------------------------------------------------------------------
# Step 8: MEME-ChIP Motif Analysis (depends on MACS2 peaks)
# -------------------------------------------------------------------------
log_info "Submitting Step 8: MEME-ChIP Motif Analysis"
JOB_MOTIF_MEME=$(submit_single_job \
    "${SCRIPT_DIR}/08_motif_meme.sh" \
    "${MOTIF_CPUS}" \
    "${MOTIF_MEM}" \
    "${MOTIF_TIME}" \
    "${JOB_MACS2}")

# -------------------------------------------------------------------------
# Step 9: deepTools Visualization (depends on dedup)
# -------------------------------------------------------------------------
log_info "Submitting Step 9: deepTools Visualization"
JOB_DEEPTOOLS=$(submit_single_job \
    "${SCRIPT_DIR}/09_deeptools.sh" \
    "${DEEPTOOLS_CPUS}" \
    "${DEEPTOOLS_MEM}" \
    "${DEEPTOOLS_TIME}" \
    "${JOB_DEDUP}")

# -------------------------------------------------------------------------
# Step 10: DiffBind Differential Binding (depends on MACS2 peaks)
# -------------------------------------------------------------------------
log_info "Submitting Step 10: DiffBind Differential Binding"
JOB_DIFFBIND=$(submit_single_job \
    "${SCRIPT_DIR}/10_diffbind_wrapper.sh" \
    "${DIFFBIND_CPUS}" \
    "${DIFFBIND_MEM}" \
    "${DIFFBIND_TIME}" \
    "${JOB_MACS2}")

# -------------------------------------------------------------------------
# Step 11: HOMER Peak Annotation (depends on MACS2 peaks)
# -------------------------------------------------------------------------
log_info "Submitting Step 11: HOMER Peak Annotation"
JOB_ANNOTATION=$(submit_single_job \
    "${SCRIPT_DIR}/11_homer_annotation.sh" \
    "${ANNOTATION_CPUS}" \
    "${ANNOTATION_MEM}" \
    "${ANNOTATION_TIME}" \
    "${JOB_MACS2}")

# -------------------------------------------------------------------------
# Step 12: MultiQC (depends on all previous steps)
# -------------------------------------------------------------------------
# Collect all final job IDs for the dependency
FINAL_DEPS="${JOB_MOTIF_HOMER}:${JOB_MOTIF_MEME}:${JOB_DEEPTOOLS}:${JOB_DIFFBIND}:${JOB_ANNOTATION}:${JOB_HOMER_PEAKS}"

log_info "Submitting Step 12: MultiQC"
JOB_MULTIQC=$(submit_single_job \
    "${SCRIPT_DIR}/12_multiqc.sh" \
    "${MULTIQC_CPUS}" \
    "${MULTIQC_MEM}" \
    "${MULTIQC_TIME}" \
    "${FINAL_DEPS}")

# -------------------------------------------------------------------------
# Summary
# -------------------------------------------------------------------------
log_step "ChIP-seq Pipeline — All Jobs Submitted"
cat <<SUMMARY

  Pipeline:  ChIP-seq
  Samples:   ${N_SAMPLES} total (${N_IP_SAMPLES} IP)
  Output:    ${OUTPUT_DIR}
  Logs:      ${LOG_DIR}

  Job Chain:
    Step  1  FastQC              ${JOB_FASTQC}
    Step  2  Trimmomatic         ${JOB_TRIM}
    Step  3  Bowtie2 Align       ${JOB_ALIGN}
    Step  4  Picard Dedup        ${JOB_DEDUP}
    Step  5  MACS2 Peaks         ${JOB_MACS2}
    Step  6  HOMER Peaks         ${JOB_HOMER_PEAKS}
    Step  7  HOMER Motifs        ${JOB_MOTIF_HOMER}
    Step  8  MEME-ChIP Motifs    ${JOB_MOTIF_MEME}
    Step  9  deepTools           ${JOB_DEEPTOOLS}
    Step 10  DiffBind            ${JOB_DIFFBIND}
    Step 11  HOMER Annotation    ${JOB_ANNOTATION}
    Step 12  MultiQC             ${JOB_MULTIQC}

  Monitor: squeue -u \$USER

SUMMARY
