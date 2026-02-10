#!/usr/bin/env bash
# run_all.sh — Bulk RNA-seq SLURM dependency chain orchestrator
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
source "${LIB_DIR}/slurm_utils.sh"

log_step "Bulk RNA-seq Pipeline — ${PROJECT_NAME}"

# Setup
setup_output_dirs "${OUTPUT_DIR}" "${LOG_DIR}"

# Generate sample list
N_SAMPLES=$(generate_sample_list "${FASTQ_DIR}" "${OUTPUT_DIR}/sample_list.txt")
SAMPLE_LIST="${OUTPUT_DIR}/sample_list.txt"
log_info "Found ${N_SAMPLES} samples"

# Step 1: FastQC (array)
JOB_FASTQC=$(submit_array_job "${SCRIPT_DIR}/01_fastqc.sh" "${N_SAMPLES}" \
    "${FASTQC_CPUS}" "${FASTQC_MEM}" "${FASTQC_TIME}" "" "${SAMPLE_LIST}")

# Step 2: Trimmomatic (array, after FastQC)
JOB_TRIM=$(submit_array_job "${SCRIPT_DIR}/02_trim.sh" "${N_SAMPLES}" \
    "${TRIM_CPUS}" "${TRIM_MEM}" "${TRIM_TIME}" "${JOB_FASTQC}" "${SAMPLE_LIST}")

# Step 3: STAR alignment (array, after trim)
JOB_ALIGN=$(submit_array_job "${SCRIPT_DIR}/03_align_star.sh" "${N_SAMPLES}" \
    "${ALIGN_CPUS}" "${ALIGN_MEM}" "${ALIGN_TIME}" "${JOB_TRIM}" "${SAMPLE_LIST}")

# Step 4: featureCounts (single, after alignment)
JOB_FC=$(submit_single_job "${SCRIPT_DIR}/04_featurecounts.sh" \
    "${FC_CPUS}" "${FC_MEM}" "${FC_TIME}" "${JOB_ALIGN}" "${SAMPLE_LIST}")

# Step 5: MultiQC (single, after featureCounts)
JOB_MULTIQC=$(submit_single_job "${SCRIPT_DIR}/05_multiqc.sh" \
    "${MULTIQC_CPUS}" "${MULTIQC_MEM}" "${MULTIQC_TIME}" "${JOB_FC}")

# Step 6: DE analysis (single, after featureCounts)
JOB_DE=$(submit_single_job "${SCRIPT_DIR}/06_de_analysis.R" \
    "${DE_CPUS}" "${DE_MEM}" "${DE_TIME}" "${JOB_FC}")

# Step 7: Enrichment (single, after DE)
JOB_ENRICH=$(submit_single_job "${SCRIPT_DIR}/07_enrichment.R" \
    "${ENRICH_CPUS}" "${ENRICH_MEM}" "${ENRICH_TIME}" "${JOB_DE}")

# Step 8: Visualization (single, after DE)
JOB_VIS=$(submit_single_job "${SCRIPT_DIR}/08_visualization.R" \
    "${VIS_CPUS}" "${VIS_MEM}" "${VIS_TIME}" "${JOB_DE}")

log_info "Pipeline submitted successfully!"
log_info "Job chain: FastQC(${JOB_FASTQC}) → Trim(${JOB_TRIM}) → STAR(${JOB_ALIGN}) → FC(${JOB_FC}) → MultiQC(${JOB_MULTIQC})"
log_info "           FC(${JOB_FC}) → DE(${JOB_DE}) → Enrichment(${JOB_ENRICH})"
log_info "           DE(${JOB_DE}) → Visualization(${JOB_VIS})"
log_info "Monitor: squeue -u \$USER"
