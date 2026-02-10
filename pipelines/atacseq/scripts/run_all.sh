#!/usr/bin/env bash
set -euo pipefail

# =============================================================================
# run_all.sh — ATAC-seq Pipeline Orchestrator
# Submits all pipeline steps as SLURM jobs with proper dependencies.
#
# Dependency chain:
#   FastQC -> Trim -> Bowtie2 -> Dedup -> MACS2 ->
#     (Nucleosome, TSS, Fragment Size in parallel) ->
#     Footprinting -> deepTools -> DiffBind -> HOMER Annotation -> MultiQC
#
# Usage: bash run_all.sh [--dry-run]
# =============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
source "${LIB_DIR}/slurm_utils.sh"

# ---------------------------------------------------------------------------
# Parse arguments
# ---------------------------------------------------------------------------
DRY_RUN="false"
for arg in "$@"; do
    case "${arg}" in
        --dry-run) DRY_RUN="true" ;;
        *) log_error "Unknown argument: ${arg}"; echo "Usage: $0 [--dry-run]"; exit 1 ;;
    esac
done

# ---------------------------------------------------------------------------
# Setup
# ---------------------------------------------------------------------------
log_step "ATAC-seq Pipeline — ${PROJECT_NAME}"
setup_output_dirs "${OUTPUT_DIR}" "${LOG_DIR}"

# Generate sample list
SAMPLE_LIST_FILE="${OUTPUT_DIR}/sample_list.txt"
N_SAMPLES=$(generate_sample_list "${FASTQ_DIR}" "${SAMPLE_LIST_FILE}")

log_info "Samples detected: ${N_SAMPLES}"
log_info "Sequencing mode: ${SEQ_MODE}"
log_info "Genome: ${GENOME}"

if [ "${DRY_RUN}" = "true" ]; then
    log_info "=== DRY RUN — No jobs will be submitted ==="
    log_info "Sample list:"
    cat "${SAMPLE_LIST_FILE}"
    log_info ""
    log_info "Pipeline steps:"
    log_info "  01_fastqc           (array, ${N_SAMPLES} tasks, ${FASTQC_CPUS} CPUs, ${FASTQC_MEM})"
    log_info "  02_trim             (array, ${N_SAMPLES} tasks, ${TRIM_CPUS} CPUs, ${TRIM_MEM})"
    log_info "  03_align_bowtie2    (array, ${N_SAMPLES} tasks, ${ALIGN_CPUS} CPUs, ${ALIGN_MEM})"
    log_info "  04_dedup_picard     (array, ${N_SAMPLES} tasks, ${DEDUP_CPUS} CPUs, ${DEDUP_MEM})"
    log_info "  05_peaks_macs2      (array, ${N_SAMPLES} tasks, ${PEAKS_CPUS} CPUs, ${PEAKS_MEM})"
    log_info "  06_nucleosome       (array, ${N_SAMPLES} tasks, ${NUC_CPUS} CPUs, ${NUC_MEM})"
    log_info "  07_tss_enrichment   (array, ${N_SAMPLES} tasks, ${TSS_CPUS} CPUs, ${TSS_MEM})"
    log_info "  08_fragment_size    (array, ${N_SAMPLES} tasks, ${FRAG_CPUS} CPUs, ${FRAG_MEM})"
    log_info "  09_footprinting     (single, ${FOOTPRINT_CPUS} CPUs, ${FOOTPRINT_MEM})"
    log_info "  10_deeptools        (single, ${DEEPTOOLS_CPUS} CPUs, ${DEEPTOOLS_MEM})"
    log_info "  11_diffbind         (single, ${DIFFBIND_CPUS} CPUs, ${DIFFBIND_MEM})"
    log_info "  12_homer_annotation (single, ${ANNOTATION_CPUS} CPUs, ${ANNOTATION_MEM})"
    log_info "  13_multiqc          (single, ${MULTIQC_CPUS} CPUs, ${MULTIQC_MEM})"
    exit 0
fi

# ---------------------------------------------------------------------------
# Step 1: FastQC (array job)
# ---------------------------------------------------------------------------
JOB_FASTQC=$(submit_array_job \
    "${SCRIPT_DIR}/01_fastqc.sh" \
    "${N_SAMPLES}" \
    "${FASTQC_CPUS}" "${FASTQC_MEM}" "${FASTQC_TIME}" \
    "" \
    "${SAMPLE_LIST_FILE}")

# ---------------------------------------------------------------------------
# Step 2: Trimmomatic (array job, depends on FastQC)
# ---------------------------------------------------------------------------
JOB_TRIM=$(submit_array_job \
    "${SCRIPT_DIR}/02_trim.sh" \
    "${N_SAMPLES}" \
    "${TRIM_CPUS}" "${TRIM_MEM}" "${TRIM_TIME}" \
    "${JOB_FASTQC}" \
    "${SAMPLE_LIST_FILE}")

# ---------------------------------------------------------------------------
# Step 3: Bowtie2 alignment (array job, depends on Trim)
# ---------------------------------------------------------------------------
JOB_ALIGN=$(submit_array_job \
    "${SCRIPT_DIR}/03_align_bowtie2.sh" \
    "${N_SAMPLES}" \
    "${ALIGN_CPUS}" "${ALIGN_MEM}" "${ALIGN_TIME}" \
    "${JOB_TRIM}" \
    "${SAMPLE_LIST_FILE}")

# ---------------------------------------------------------------------------
# Step 4: Picard MarkDuplicates (array job, depends on Align)
# ---------------------------------------------------------------------------
JOB_DEDUP=$(submit_array_job \
    "${SCRIPT_DIR}/04_dedup_picard.sh" \
    "${N_SAMPLES}" \
    "${DEDUP_CPUS}" "${DEDUP_MEM}" "${DEDUP_TIME}" \
    "${JOB_ALIGN}" \
    "${SAMPLE_LIST_FILE}")

# ---------------------------------------------------------------------------
# Step 5: MACS2 peak calling (array job, depends on Dedup)
# ---------------------------------------------------------------------------
JOB_PEAKS=$(submit_array_job \
    "${SCRIPT_DIR}/05_peaks_macs2.sh" \
    "${N_SAMPLES}" \
    "${PEAKS_CPUS}" "${PEAKS_MEM}" "${PEAKS_TIME}" \
    "${JOB_DEDUP}" \
    "${SAMPLE_LIST_FILE}")

# ---------------------------------------------------------------------------
# Steps 6, 7, 8: Nucleosome, TSS, Fragment Size (parallel, depend on MACS2/Dedup)
# ---------------------------------------------------------------------------
JOB_NUC=$(submit_array_job \
    "${SCRIPT_DIR}/06_nucleosome_positioning.sh" \
    "${N_SAMPLES}" \
    "${NUC_CPUS}" "${NUC_MEM}" "${NUC_TIME}" \
    "${JOB_DEDUP}" \
    "${SAMPLE_LIST_FILE}")

JOB_TSS=$(submit_array_job \
    "${SCRIPT_DIR}/07_tss_enrichment.sh" \
    "${N_SAMPLES}" \
    "${TSS_CPUS}" "${TSS_MEM}" "${TSS_TIME}" \
    "${JOB_DEDUP}" \
    "${SAMPLE_LIST_FILE}")

JOB_FRAG=$(submit_array_job \
    "${SCRIPT_DIR}/08_fragment_size.sh" \
    "${N_SAMPLES}" \
    "${FRAG_CPUS}" "${FRAG_MEM}" "${FRAG_TIME}" \
    "${JOB_DEDUP}" \
    "${SAMPLE_LIST_FILE}")

# Combined dependency for parallel QC steps + peaks
QC_DEPS="${JOB_PEAKS}:${JOB_NUC}:${JOB_TSS}:${JOB_FRAG}"

# ---------------------------------------------------------------------------
# Step 9: Footprinting (single job, depends on peaks + dedup)
# ---------------------------------------------------------------------------
JOB_FOOTPRINT=$(submit_single_job \
    "${SCRIPT_DIR}/09_footprinting_hint.sh" \
    "${FOOTPRINT_CPUS}" "${FOOTPRINT_MEM}" "${FOOTPRINT_TIME}" \
    "${JOB_PEAKS}" \
    "${SAMPLE_LIST_FILE}")

# ---------------------------------------------------------------------------
# Step 10: deepTools (single job, depends on all parallel QC + peaks)
# ---------------------------------------------------------------------------
JOB_DEEPTOOLS=$(submit_single_job \
    "${SCRIPT_DIR}/10_deeptools.sh" \
    "${DEEPTOOLS_CPUS}" "${DEEPTOOLS_MEM}" "${DEEPTOOLS_TIME}" \
    "${QC_DEPS}" \
    "${SAMPLE_LIST_FILE}")

# ---------------------------------------------------------------------------
# Step 11: DiffBind (single job, depends on deepTools)
# ---------------------------------------------------------------------------
JOB_DIFFBIND=$(submit_single_job \
    "${SCRIPT_DIR}/11_diffbind_wrapper.sh" \
    "${DIFFBIND_CPUS}" "${DIFFBIND_MEM}" "${DIFFBIND_TIME}" \
    "${JOB_DEEPTOOLS}" \
    "")

# ---------------------------------------------------------------------------
# Step 12: HOMER Annotation (single job, depends on DiffBind + deepTools)
# ---------------------------------------------------------------------------
JOB_HOMER=$(submit_single_job \
    "${SCRIPT_DIR}/12_homer_annotation.sh" \
    "${ANNOTATION_CPUS}" "${ANNOTATION_MEM}" "${ANNOTATION_TIME}" \
    "${JOB_DIFFBIND}" \
    "${SAMPLE_LIST_FILE}")

# ---------------------------------------------------------------------------
# Step 13: MultiQC (single job, depends on all previous)
# ---------------------------------------------------------------------------
FINAL_DEPS="${JOB_HOMER}:${JOB_FOOTPRINT}"

JOB_MULTIQC=$(submit_single_job \
    "${SCRIPT_DIR}/13_multiqc.sh" \
    "${MULTIQC_CPUS}" "${MULTIQC_MEM}" "${MULTIQC_TIME}" \
    "${FINAL_DEPS}" \
    "")

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
log_step "Pipeline Submitted Successfully"

cat <<SUMMARY
Job Summary:
  01 FastQC:                ${JOB_FASTQC}  (array, ${N_SAMPLES} tasks)
  02 Trim:                  ${JOB_TRIM}  (array, ${N_SAMPLES} tasks)
  03 Bowtie2:               ${JOB_ALIGN}  (array, ${N_SAMPLES} tasks)
  04 Dedup:                 ${JOB_DEDUP}  (array, ${N_SAMPLES} tasks)
  05 MACS2:                 ${JOB_PEAKS}  (array, ${N_SAMPLES} tasks)
  06 Nucleosome:            ${JOB_NUC}  (array, ${N_SAMPLES} tasks)
  07 TSS Enrichment:        ${JOB_TSS}  (array, ${N_SAMPLES} tasks)
  08 Fragment Size:         ${JOB_FRAG}  (array, ${N_SAMPLES} tasks)
  09 Footprinting:          ${JOB_FOOTPRINT}  (single)
  10 deepTools:             ${JOB_DEEPTOOLS}  (single)
  11 DiffBind:              ${JOB_DIFFBIND}  (single)
  12 HOMER Annotation:      ${JOB_HOMER}  (single)
  13 MultiQC:               ${JOB_MULTIQC}  (single)

Monitor with: squeue -u \$USER
Logs:         ${LOG_DIR}/
SUMMARY
