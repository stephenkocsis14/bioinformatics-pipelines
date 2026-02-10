#!/usr/bin/env bash
# =============================================================================
# slurm_utils.sh — SLURM job submission utilities
# Source this file in run_all.sh scripts: source "${LIB_DIR}/slurm_utils.sh"
# =============================================================================

# ---------------------------------------------------------------------------
# Extract job ID from sbatch output
# ---------------------------------------------------------------------------
# sbatch output format: "Submitted batch job 12345678"
# Usage: JOB_ID=$(extract_job_id "${SBATCH_OUTPUT}")
extract_job_id() {
    local sbatch_output="${1:?Usage: extract_job_id <sbatch_output>}"
    local job_id
    job_id=$(echo "${sbatch_output}" | grep -oP '\d+$')
    if [ -z "${job_id}" ]; then
        log_error "Failed to extract job ID from: ${sbatch_output}"
        exit 1
    fi
    echo "${job_id}"
}

# ---------------------------------------------------------------------------
# Submit array job
# ---------------------------------------------------------------------------
# Usage: JOB_ID=$(submit_array_job <script> <n_samples> <cpus> <mem> <time> [dependency_job_id] [extra_args...])
# Returns: job ID
submit_array_job() {
    local script="${1:?Usage: submit_array_job <script> <n_samples> <cpus> <mem> <time> [dep_id] [extra_args...]}"
    local n_samples="${2:?}"
    local cpus="${3:?}"
    local mem="${4:?}"
    local time="${5:?}"
    local dep_id="${6:-}"
    shift 6 2>/dev/null || shift $#
    local extra_args=("$@")

    local sbatch_args=(
        --array="1-${n_samples}"
        --cpus-per-task="${cpus}"
        --mem="${mem}"
        --time="${time}"
        --partition="${SLURM_PARTITION:-compute}"
        --account="${SLURM_ACCOUNT:-default}"
        --output="${LOG_DIR}/%x_%A_%a.out"
        --error="${LOG_DIR}/%x_%A_%a.err"
    )

    [ -n "${SLURM_MAIL_USER:-}" ] && sbatch_args+=(--mail-user="${SLURM_MAIL_USER}" --mail-type=FAIL)
    [ -n "${dep_id}" ] && sbatch_args+=(--dependency="afterok:${dep_id}")

    log_info "Submitting array job: ${script} (${n_samples} samples, ${cpus} CPUs, ${mem} mem, ${time} time)"
    local output
    output=$(sbatch "${sbatch_args[@]}" "${script}" "${extra_args[@]}")
    local job_id
    job_id=$(extract_job_id "${output}")
    log_info "Submitted job ${job_id}: $(basename "${script}")"
    echo "${job_id}"
}

# ---------------------------------------------------------------------------
# Submit single job
# ---------------------------------------------------------------------------
# Usage: JOB_ID=$(submit_single_job <script> <cpus> <mem> <time> [dependency_job_id] [extra_args...])
# Returns: job ID
submit_single_job() {
    local script="${1:?Usage: submit_single_job <script> <cpus> <mem> <time> [dep_id] [extra_args...]}"
    local cpus="${2:?}"
    local mem="${3:?}"
    local time="${4:?}"
    local dep_id="${5:-}"
    shift 5 2>/dev/null || shift $#
    local extra_args=("$@")

    local sbatch_args=(
        --cpus-per-task="${cpus}"
        --mem="${mem}"
        --time="${time}"
        --partition="${SLURM_PARTITION:-compute}"
        --account="${SLURM_ACCOUNT:-default}"
        --output="${LOG_DIR}/%x_%j.out"
        --error="${LOG_DIR}/%x_%j.err"
    )

    [ -n "${SLURM_MAIL_USER:-}" ] && sbatch_args+=(--mail-user="${SLURM_MAIL_USER}" --mail-type=FAIL)
    [ -n "${dep_id}" ] && sbatch_args+=(--dependency="afterok:${dep_id}")

    log_info "Submitting single job: ${script} (${cpus} CPUs, ${mem} mem, ${time} time)"
    local output
    output=$(sbatch "${sbatch_args[@]}" "${script}" "${extra_args[@]}")
    local job_id
    job_id=$(extract_job_id "${output}")
    log_info "Submitted job ${job_id}: $(basename "${script}")"
    echo "${job_id}"
}
