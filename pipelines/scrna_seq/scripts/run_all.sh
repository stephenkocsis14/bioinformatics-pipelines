#!/usr/bin/env bash
# run_all.sh — scRNA-seq SLURM dependency chain orchestrator
#
# Submits all pipeline steps with correct SLURM dependency chains:
#   Cell Ranger (array) -> velocyto (array)
#   Cell Ranger -> Seurat QC -> Seurat integration -> Seurat clustering -> annotation
#   Cell Ranger -> Scanpy QC -> Scanpy integration -> Scanpy clustering
#   annotation -> pseudobulk DE, FindMarkers, Monocle3, CellChat, LIANA
#   Scanpy clustering + velocyto -> scVelo
#   FindMarkers + pseudobulk DE -> enrichment
#   Scanpy clustering -> Scanpy visualization
#
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
source "${LIB_DIR}/slurm_utils.sh"

log_step "scRNA-seq Pipeline — ${PROJECT_NAME}"

setup_output_dirs "${OUTPUT_DIR}" "${LOG_DIR}"

N_SAMPLES=$(generate_sample_list "${FASTQ_DIR}" "${OUTPUT_DIR}/sample_list.txt")
SAMPLE_LIST="${OUTPUT_DIR}/sample_list.txt"
log_info "Found ${N_SAMPLES} samples"

# ── Step 1: Cell Ranger (array) ──────────────────────────────────────────────
JOB_CR=$(submit_array_job "${SCRIPT_DIR}/01_cellranger.sh" "${N_SAMPLES}" \
    "${CELLRANGER_CPUS}" "${CELLRANGER_MEM}" "${CELLRANGER_TIME}" "" "${SAMPLE_LIST}")

# ── Step 2: velocyto (array, after Cell Ranger) ─────────────────────────────
JOB_VELO=$(submit_array_job "${SCRIPT_DIR}/02_velocyto.sh" "${N_SAMPLES}" \
    "${VELOCYTO_CPUS}" "${VELOCYTO_MEM}" "${VELOCYTO_TIME}" "${JOB_CR}" "${SAMPLE_LIST}")

# ── Step 3: Seurat QC (after Cell Ranger) ────────────────────────────────────
JOB_SQC=$(submit_single_job "${SCRIPT_DIR}/03_seurat_qc.R" \
    "${SEURAT_QC_CPUS}" "${SEURAT_QC_MEM}" "${SEURAT_QC_TIME}" "${JOB_CR}")

# ── Step 4: Scanpy QC (after Cell Ranger) ────────────────────────────────────
JOB_SCQC=$(submit_single_job "${SCRIPT_DIR}/04_scanpy_qc.py" \
    "${SCANPY_QC_CPUS}" "${SCANPY_QC_MEM}" "${SCANPY_QC_TIME}" "${JOB_CR}")

# ── Step 5: Seurat integration (after Seurat QC) ────────────────────────────
JOB_SINT=$(submit_single_job "${SCRIPT_DIR}/05_seurat_integration.R" \
    "${INTEGRATION_CPUS}" "${INTEGRATION_MEM}" "${INTEGRATION_TIME}" "${JOB_SQC}")

# ── Step 6: Scanpy integration (after Scanpy QC) ────────────────────────────
JOB_SCINT=$(submit_single_job "${SCRIPT_DIR}/06_scanpy_integration.py" \
    "${INTEGRATION_CPUS}" "${INTEGRATION_MEM}" "${INTEGRATION_TIME}" "${JOB_SCQC}")

# ── Step 7: Seurat clustering (after Seurat integration) ────────────────────
JOB_SCLUST=$(submit_single_job "${SCRIPT_DIR}/07_seurat_clustering.R" \
    "${CLUSTERING_CPUS}" "${CLUSTERING_MEM}" "${CLUSTERING_TIME}" "${JOB_SINT}")

# ── Step 8: Scanpy clustering (after Scanpy integration) ────────────────────
JOB_SCCLUST=$(submit_single_job "${SCRIPT_DIR}/08_scanpy_clustering.py" \
    "${CLUSTERING_CPUS}" "${CLUSTERING_MEM}" "${CLUSTERING_TIME}" "${JOB_SCINT}")

# ── Step 9: Cell type annotation (after Seurat clustering) ──────────────────
JOB_ANNOT=$(submit_single_job "${SCRIPT_DIR}/09_celltype_annotation.R" \
    "${ANNOTATION_CPUS}" "${ANNOTATION_MEM}" "${ANNOTATION_TIME}" "${JOB_SCLUST}")

# ── Step 10: Pseudobulk DE (after annotation) ───────────────────────────────
JOB_PBDE=$(submit_single_job "${SCRIPT_DIR}/10_de_pseudobulk.R" \
    "${DE_CPUS}" "${DE_MEM}" "${DE_TIME}" "${JOB_ANNOT}")

# ── Step 11: FindMarkers (after annotation) ─────────────────────────────────
JOB_FM=$(submit_single_job "${SCRIPT_DIR}/11_de_findmarkers.R" \
    "${DE_CPUS}" "${DE_MEM}" "${DE_TIME}" "${JOB_ANNOT}")

# ── Step 12: Monocle3 trajectory (after annotation) ─────────────────────────
JOB_MONO=$(submit_single_job "${SCRIPT_DIR}/12_trajectory_monocle3.R" \
    "${TRAJECTORY_CPUS}" "${TRAJECTORY_MEM}" "${TRAJECTORY_TIME}" "${JOB_ANNOT}")

# ── Step 13: scVelo trajectory (after Scanpy clustering + velocyto) ─────────
JOB_SCVELO=$(submit_single_job "${SCRIPT_DIR}/13_trajectory_scvelo.py" \
    "${TRAJECTORY_CPUS}" "${TRAJECTORY_MEM}" "${TRAJECTORY_TIME}" "${JOB_SCCLUST}:${JOB_VELO}")

# ── Step 14: CellChat (after annotation) ────────────────────────────────────
JOB_CC=$(submit_single_job "${SCRIPT_DIR}/14_cellchat.R" \
    "${COMMUNICATION_CPUS}" "${COMMUNICATION_MEM}" "${COMMUNICATION_TIME}" "${JOB_ANNOT}")

# ── Step 15: LIANA (after annotation) ───────────────────────────────────────
JOB_LIANA=$(submit_single_job "${SCRIPT_DIR}/15_liana.R" \
    "${COMMUNICATION_CPUS}" "${COMMUNICATION_MEM}" "${COMMUNICATION_TIME}" "${JOB_ANNOT}")

# ── Step 16: Enrichment (after FindMarkers + pseudobulk DE) ─────────────────
JOB_ENRICH=$(submit_single_job "${SCRIPT_DIR}/16_enrichment.R" \
    "${ENRICHMENT_CPUS}" "${ENRICHMENT_MEM}" "${ENRICHMENT_TIME}" "${JOB_FM}:${JOB_PBDE}")

# ── Step 17: Scanpy visualization (after Scanpy clustering) ─────────────────
JOB_SCVIS=$(submit_single_job "${SCRIPT_DIR}/17_scanpy_visualization.py" \
    "${VIS_CPUS}" "${VIS_MEM}" "${VIS_TIME}" "${JOB_SCCLUST}")

# ── Summary ──────────────────────────────────────────────────────────────────
log_info "Pipeline submitted successfully!"
log_info ""
log_info "Job dependency chain:"
log_info "  Cell Ranger (${JOB_CR})"
log_info "    ├── velocyto (${JOB_VELO})"
log_info "    ├── Seurat QC (${JOB_SQC})"
log_info "    │     └── Seurat integration (${JOB_SINT})"
log_info "    │           └── Seurat clustering (${JOB_SCLUST})"
log_info "    │                 └── Cell type annotation (${JOB_ANNOT})"
log_info "    │                       ├── Pseudobulk DE (${JOB_PBDE}) ──┐"
log_info "    │                       ├── FindMarkers (${JOB_FM}) ──────┤"
log_info "    │                       │                                  └── Enrichment (${JOB_ENRICH})"
log_info "    │                       ├── Monocle3 (${JOB_MONO})"
log_info "    │                       ├── CellChat (${JOB_CC})"
log_info "    │                       └── LIANA (${JOB_LIANA})"
log_info "    └── Scanpy QC (${JOB_SCQC})"
log_info "          └── Scanpy integration (${JOB_SCINT})"
log_info "                └── Scanpy clustering (${JOB_SCCLUST})"
log_info "                      ├── scVelo (${JOB_SCVELO}) [+ velocyto]"
log_info "                      └── Scanpy visualization (${JOB_SCVIS})"
log_info ""
log_info "Monitor: squeue -u \$USER"
log_info "Cancel:  scancel <job_id>"
