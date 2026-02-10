#!/usr/bin/env bash
# run_all.sh — WGS Pipeline SLURM dependency chain orchestrator
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
source "${LIB_DIR}/slurm_utils.sh"

log_step "WGS Pipeline — ${PROJECT_NAME}"

# Setup
setup_output_dirs "${OUTPUT_DIR}" "${LOG_DIR}"

# Generate sample list
N_SAMPLES=$(generate_sample_list "${FASTQ_DIR}" "${OUTPUT_DIR}/sample_list.txt")
SAMPLE_LIST="${OUTPUT_DIR}/sample_list.txt"
log_info "Found ${N_SAMPLES} samples"

# ============================================================================
# Phase 1: Preprocessing (sequential)
# ============================================================================

# Step 1: FastQC (array)
JOB_FASTQC=$(submit_array_job "${SCRIPT_DIR}/01_fastqc.sh" "${N_SAMPLES}" \
    "${FASTQC_CPUS}" "${FASTQC_MEM}" "${FASTQC_TIME}" "" "${SAMPLE_LIST}")

# Step 2: Trimmomatic (array, after FastQC)
JOB_TRIM=$(submit_array_job "${SCRIPT_DIR}/02_trim.sh" "${N_SAMPLES}" \
    "${TRIM_CPUS}" "${TRIM_MEM}" "${TRIM_TIME}" "${JOB_FASTQC}" "${SAMPLE_LIST}")

# Step 3: BWA-MEM alignment (array, after trim)
JOB_ALIGN=$(submit_array_job "${SCRIPT_DIR}/03_align_bwa.sh" "${N_SAMPLES}" \
    "${ALIGN_CPUS}" "${ALIGN_MEM}" "${ALIGN_TIME}" "${JOB_TRIM}" "${SAMPLE_LIST}")

# Step 4: Picard MarkDuplicates (array, after alignment)
JOB_DEDUP=$(submit_array_job "${SCRIPT_DIR}/04_dedup_picard.sh" "${N_SAMPLES}" \
    "${DEDUP_CPUS}" "${DEDUP_MEM}" "${DEDUP_TIME}" "${JOB_ALIGN}" "${SAMPLE_LIST}")

# Step 5: BQSR (array, after dedup)
JOB_BQSR=$(submit_array_job "${SCRIPT_DIR}/05_bqsr.sh" "${N_SAMPLES}" \
    "${BQSR_CPUS}" "${BQSR_MEM}" "${BQSR_TIME}" "${JOB_DEDUP}" "${SAMPLE_LIST}")

# ============================================================================
# Phase 2: Variant Calling (parallel after BQSR)
# ============================================================================

# Step 6a: HaplotypeCaller per-sample GVCF (array, after BQSR)
JOB_HC_PERSAMPLE=$(submit_array_job "${SCRIPT_DIR}/06_haplotypecaller.sh" "${N_SAMPLES}" \
    "${HC_CPUS}" "${HC_MEM}" "${HC_TIME}" "${JOB_BQSR}" "${SAMPLE_LIST}" "per_sample")

# Step 6b: HaplotypeCaller joint genotyping + filtering (single, after all per-sample GVCFs)
JOB_HC_JOINT=$(submit_single_job "${SCRIPT_DIR}/06_haplotypecaller.sh" \
    "${HC_CPUS}" "${HC_MEM}" "${HC_TIME}" "${JOB_HC_PERSAMPLE}" "${SAMPLE_LIST}" "joint")

# Step 7: DeepVariant (array, after BQSR)
JOB_DV=$(submit_array_job "${SCRIPT_DIR}/07_deepvariant.sh" "${N_SAMPLES}" \
    "${DV_CPUS}" "${DV_MEM}" "${DV_TIME}" "${JOB_BQSR}" "${SAMPLE_LIST}")

# Step 8: Mutect2 (array, after BQSR)
JOB_M2=$(submit_array_job "${SCRIPT_DIR}/08_mutect2.sh" "${N_SAMPLES}" \
    "${MUTECT2_CPUS}" "${MUTECT2_MEM}" "${MUTECT2_TIME}" "${JOB_BQSR}" "${SAMPLE_LIST}")

# Step 9: Strelka2 (array, after BQSR)
JOB_S2=$(submit_array_job "${SCRIPT_DIR}/09_strelka2.sh" "${N_SAMPLES}" \
    "${STRELKA2_CPUS}" "${STRELKA2_MEM}" "${STRELKA2_TIME}" "${JOB_BQSR}" "${SAMPLE_LIST}")

# Step 10: Manta SV (array, after BQSR)
JOB_MANTA=$(submit_array_job "${SCRIPT_DIR}/10_sv_manta.sh" "${N_SAMPLES}" \
    "${MANTA_CPUS}" "${MANTA_MEM}" "${MANTA_TIME}" "${JOB_BQSR}" "${SAMPLE_LIST}")

# Step 11: DELLY SV (array, after BQSR)
JOB_DELLY=$(submit_array_job "${SCRIPT_DIR}/11_sv_delly.sh" "${N_SAMPLES}" \
    "${DELLY_CPUS}" "${DELLY_MEM}" "${DELLY_TIME}" "${JOB_BQSR}" "${SAMPLE_LIST}")

# ============================================================================
# Phase 3: Annotation (after all callers complete)
# ============================================================================

# Collect all caller job IDs for dependency
ALL_CALLERS_DEP="${JOB_HC_JOINT}:${JOB_DV}:${JOB_M2}:${JOB_S2}:${JOB_MANTA}:${JOB_DELLY}"

# Step 12: VEP annotation (single, after all callers)
JOB_VEP=$(submit_single_job "${SCRIPT_DIR}/12_annotate_vep.sh" \
    "${VEP_CPUS}" "${VEP_MEM}" "${VEP_TIME}" "${ALL_CALLERS_DEP}")

# Step 13: ANNOVAR annotation (single, after all callers)
JOB_ANNOVAR=$(submit_single_job "${SCRIPT_DIR}/13_annotate_annovar.sh" \
    "${ANNOVAR_CPUS}" "${ANNOVAR_MEM}" "${ANNOVAR_TIME}" "${ALL_CALLERS_DEP}")

# ============================================================================
# Phase 4: Reporting (after annotation)
# ============================================================================

# Step 14: MultiQC (single, after VEP + ANNOVAR)
ANNOTATION_DEP="${JOB_VEP}:${JOB_ANNOVAR}"
JOB_MULTIQC=$(submit_single_job "${SCRIPT_DIR}/14_multiqc.sh" \
    "${MULTIQC_CPUS}" "${MULTIQC_MEM}" "${MULTIQC_TIME}" "${ANNOTATION_DEP}")

# ============================================================================
# Summary
# ============================================================================
log_info "WGS pipeline submitted successfully!"
log_info ""
log_info "Phase 1 — Preprocessing:"
log_info "  FastQC(${JOB_FASTQC}) -> Trim(${JOB_TRIM}) -> BWA(${JOB_ALIGN}) -> Dedup(${JOB_DEDUP}) -> BQSR(${JOB_BQSR})"
log_info ""
log_info "Phase 2 — Variant Calling (parallel after BQSR):"
log_info "  HaplotypeCaller: per-sample(${JOB_HC_PERSAMPLE}) -> joint(${JOB_HC_JOINT})"
log_info "  DeepVariant(${JOB_DV})"
log_info "  Mutect2(${JOB_M2})"
log_info "  Strelka2(${JOB_S2})"
log_info "  Manta(${JOB_MANTA})"
log_info "  DELLY(${JOB_DELLY})"
log_info ""
log_info "Phase 3 — Annotation (after all callers):"
log_info "  VEP(${JOB_VEP})"
log_info "  ANNOVAR(${JOB_ANNOVAR})"
log_info ""
log_info "Phase 4 — Reporting:"
log_info "  MultiQC(${JOB_MULTIQC})"
log_info ""
log_info "Monitor: squeue -u \$USER"
