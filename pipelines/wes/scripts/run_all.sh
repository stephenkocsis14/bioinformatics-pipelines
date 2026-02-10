#!/usr/bin/env bash
# =============================================================================
# WES Pipeline Orchestrator
# Submits all pipeline steps as SLURM jobs with proper dependencies.
#
# Usage:
#   bash scripts/run_all.sh                    # Run full pipeline
#   bash scripts/run_all.sh --from 05          # Resume from step 05 (BQSR)
#   bash scripts/run_all.sh --dry-run          # Print jobs without submitting
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
source "${LIB_DIR}/slurm_utils.sh"

# -------------------------------------------------------------------------
# Parse arguments
# -------------------------------------------------------------------------
START_STEP="01"
DRY_RUN=false

while [[ $# -gt 0 ]]; do
    case "$1" in
        --from)
            START_STEP="${2}"
            shift 2
            ;;
        --dry-run)
            DRY_RUN=true
            shift
            ;;
        *)
            log_error "Unknown argument: $1"
            echo "Usage: $0 [--from STEP] [--dry-run]"
            exit 1
            ;;
    esac
done

log_step "WES Pipeline Orchestrator"
log_info "Project: ${PROJECT_NAME}"
log_info "Output:  ${OUTPUT_DIR}"
log_info "Starting from step: ${START_STEP}"

# -------------------------------------------------------------------------
# Setup directories
# -------------------------------------------------------------------------
setup_output_dirs "${OUTPUT_DIR}" "${LOG_DIR}"

# -------------------------------------------------------------------------
# Generate sample list
# -------------------------------------------------------------------------
SAMPLE_LIST_FILE="${OUTPUT_DIR}/sample_list.txt"
N_SAMPLES=$(generate_sample_list "${FASTQ_DIR}" "${SAMPLE_LIST_FILE}")
log_info "Found ${N_SAMPLES} samples"

if [ "${N_SAMPLES}" -eq 0 ]; then
    log_error "No samples found. Check FASTQ_DIR: ${FASTQ_DIR}"
    exit 1
fi

# -------------------------------------------------------------------------
# Dry-run wrapper
# -------------------------------------------------------------------------
if [ "${DRY_RUN}" = true ]; then
    submit_array_job() {
        local script="$1"; local n="$2"; local cpus="$3"; local mem="$4"; local time="$5"
        echo "[DRY-RUN] Array job: $(basename "${script}") | ${n} samples | ${cpus} CPUs | ${mem} mem | ${time}"
        echo "DRY_RUN_$(basename "${script}" .sh)"
    }
    submit_single_job() {
        local script="$1"; local cpus="$2"; local mem="$3"; local time="$4"
        echo "[DRY-RUN] Single job: $(basename "${script}") | ${cpus} CPUs | ${mem} mem | ${time}"
        echo "DRY_RUN_$(basename "${script}" .sh)"
    }
fi

# -------------------------------------------------------------------------
# Helper: check if step should run
# -------------------------------------------------------------------------
should_run() {
    local step="$1"
    [[ "${step}" >= "${START_STEP}" ]]
}

# -------------------------------------------------------------------------
# Submit pipeline steps with SLURM dependencies
# -------------------------------------------------------------------------
DEP_FASTQC=""
DEP_TRIM=""
DEP_ALIGN=""
DEP_DEDUP=""
DEP_BQSR=""
DEP_HC=""
DEP_DV=""
DEP_MUTECT2=""
DEP_STRELKA2=""
DEP_MANTA=""
DEP_DELLY=""
DEP_VEP=""
DEP_ANNOVAR=""
DEP_EXOMEQC=""

# Step 01: FastQC
if should_run "01"; then
    DEP_FASTQC=$(submit_array_job \
        "${SCRIPT_DIR}/01_fastqc.sh" \
        "${N_SAMPLES}" "${FASTQC_CPUS}" "${FASTQC_MEM}" "${FASTQC_TIME}" \
        "" "${SAMPLE_LIST_FILE}")
fi

# Step 02: Trimmomatic
if should_run "02"; then
    DEP_TRIM=$(submit_array_job \
        "${SCRIPT_DIR}/02_trim.sh" \
        "${N_SAMPLES}" "${TRIM_CPUS}" "${TRIM_MEM}" "${TRIM_TIME}" \
        "${DEP_FASTQC}" "${SAMPLE_LIST_FILE}")
fi

# Step 03: BWA-MEM Alignment
if should_run "03"; then
    DEP_ALIGN=$(submit_array_job \
        "${SCRIPT_DIR}/03_align_bwa.sh" \
        "${N_SAMPLES}" "${ALIGN_CPUS}" "${ALIGN_MEM}" "${ALIGN_TIME}" \
        "${DEP_TRIM}" "${SAMPLE_LIST_FILE}")
fi

# Step 04: Picard MarkDuplicates
if should_run "04"; then
    DEP_DEDUP=$(submit_array_job \
        "${SCRIPT_DIR}/04_dedup_picard.sh" \
        "${N_SAMPLES}" "${DEDUP_CPUS}" "${DEDUP_MEM}" "${DEDUP_TIME}" \
        "${DEP_ALIGN}" "${SAMPLE_LIST_FILE}")
fi

# Step 05: GATK BQSR (with exome interval restriction)
if should_run "05"; then
    DEP_BQSR=$(submit_array_job \
        "${SCRIPT_DIR}/05_bqsr.sh" \
        "${N_SAMPLES}" "${BQSR_CPUS}" "${BQSR_MEM}" "${BQSR_TIME}" \
        "${DEP_DEDUP}" "${SAMPLE_LIST_FILE}")
fi

# Step 06: GATK HaplotypeCaller (with exome interval restriction)
if should_run "06"; then
    DEP_HC=$(submit_array_job \
        "${SCRIPT_DIR}/06_haplotypecaller.sh" \
        "${N_SAMPLES}" "${HC_CPUS}" "${HC_MEM}" "${HC_TIME}" \
        "${DEP_BQSR}" "${SAMPLE_LIST_FILE}")
fi

# Step 07: DeepVariant (with --regions for exome)
if should_run "07"; then
    DEP_DV=$(submit_array_job \
        "${SCRIPT_DIR}/07_deepvariant.sh" \
        "${N_SAMPLES}" "${DV_CPUS}" "${DV_MEM}" "${DV_TIME}" \
        "${DEP_BQSR}" "${SAMPLE_LIST_FILE}")
fi

# Step 08: Mutect2 (with exome interval restriction)
if should_run "08"; then
    DEP_MUTECT2=$(submit_array_job \
        "${SCRIPT_DIR}/08_mutect2.sh" \
        "${N_SAMPLES}" "${MUTECT2_CPUS}" "${MUTECT2_MEM}" "${MUTECT2_TIME}" \
        "${DEP_BQSR}" "${SAMPLE_LIST_FILE}")
fi

# Step 10: Manta SV calling (with exome call regions) — runs before Strelka2
if should_run "10"; then
    DEP_MANTA=$(submit_array_job \
        "${SCRIPT_DIR}/10_sv_manta.sh" \
        "${N_SAMPLES}" "${MANTA_CPUS}" "${MANTA_MEM}" "${MANTA_TIME}" \
        "${DEP_BQSR}" "${SAMPLE_LIST_FILE}")
fi

# Step 09: Strelka2 (with --callRegions and --exome) — depends on Manta for indel candidates
if should_run "09"; then
    DEP_STRELKA2=$(submit_array_job \
        "${SCRIPT_DIR}/09_strelka2.sh" \
        "${N_SAMPLES}" "${STRELKA2_CPUS}" "${STRELKA2_MEM}" "${STRELKA2_TIME}" \
        "${DEP_MANTA}" "${SAMPLE_LIST_FILE}")
fi

# Step 11: DELLY SV calling (genome-wide, post-hoc filtered to exome)
if should_run "11"; then
    DEP_DELLY=$(submit_array_job \
        "${SCRIPT_DIR}/11_sv_delly.sh" \
        "${N_SAMPLES}" "${DELLY_CPUS}" "${DELLY_MEM}" "${DELLY_TIME}" \
        "${DEP_BQSR}" "${SAMPLE_LIST_FILE}")
fi

# Step 12: VEP annotation — depends on all variant callers
if should_run "12"; then
    # Wait for all upstream callers
    VEP_DEP=""
    for dep in "${DEP_HC}" "${DEP_DV}" "${DEP_MUTECT2}" "${DEP_STRELKA2}"; do
        if [ -n "${dep}" ]; then
            VEP_DEP="${VEP_DEP:+${VEP_DEP}:}${dep}"
        fi
    done

    DEP_VEP=$(submit_array_job \
        "${SCRIPT_DIR}/12_annotate_vep.sh" \
        "${N_SAMPLES}" "${VEP_CPUS}" "${VEP_MEM}" "${VEP_TIME}" \
        "${VEP_DEP}" "${SAMPLE_LIST_FILE}")
fi

# Step 13: ANNOVAR annotation — depends on all variant callers
if should_run "13"; then
    ANNOVAR_DEP=""
    for dep in "${DEP_HC}" "${DEP_DV}" "${DEP_MUTECT2}" "${DEP_STRELKA2}"; do
        if [ -n "${dep}" ]; then
            ANNOVAR_DEP="${ANNOVAR_DEP:+${ANNOVAR_DEP}:}${dep}"
        fi
    done

    DEP_ANNOVAR=$(submit_array_job \
        "${SCRIPT_DIR}/13_annotate_annovar.sh" \
        "${N_SAMPLES}" "${ANNOVAR_CPUS}" "${ANNOVAR_MEM}" "${ANNOVAR_TIME}" \
        "${ANNOVAR_DEP}" "${SAMPLE_LIST_FILE}")
fi

# Step 14: Exome QC (WES-specific — CollectHsMetrics) — depends on BQSR
if should_run "14"; then
    DEP_EXOMEQC=$(submit_array_job \
        "${SCRIPT_DIR}/14_exome_qc.sh" \
        "${N_SAMPLES}" "${EXOMEQC_CPUS}" "${EXOMEQC_MEM}" "${EXOMEQC_TIME}" \
        "${DEP_BQSR}" "${SAMPLE_LIST_FILE}")
fi

# Step 15: MultiQC — depends on all previous steps
if should_run "15"; then
    MULTIQC_DEP=""
    for dep in "${DEP_FASTQC}" "${DEP_VEP}" "${DEP_ANNOVAR}" "${DEP_EXOMEQC}" "${DEP_DELLY}" "${DEP_MANTA}"; do
        if [ -n "${dep}" ]; then
            MULTIQC_DEP="${MULTIQC_DEP:+${MULTIQC_DEP}:}${dep}"
        fi
    done

    submit_single_job \
        "${SCRIPT_DIR}/15_multiqc.sh" \
        "${MULTIQC_CPUS}" "${MULTIQC_MEM}" "${MULTIQC_TIME}" \
        "${MULTIQC_DEP}"
fi

log_step "WES Pipeline — All Jobs Submitted"
log_info "Monitor jobs with: squeue -u \$USER"
log_info "Check logs in: ${LOG_DIR}"
