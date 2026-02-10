#!/usr/bin/env bash
# =============================================================================
# config_template.sh — Annotated configuration template
# Copy this to your pipeline directory as config.sh and customize.
# =============================================================================

# ---------------------------------------------------------------------------
# Project
# ---------------------------------------------------------------------------
PROJECT_NAME="my_project"
PROJECT_DIR="/path/to/project"
PIPELINE_DIR="${PROJECT_DIR}/pipelines/bulk_rnaseq"     # adjust per pipeline
LIB_DIR="${PROJECT_DIR}/lib"

# ---------------------------------------------------------------------------
# Source shared libraries
# ---------------------------------------------------------------------------
source "${LIB_DIR}/genome_refs.sh"
source "${LIB_DIR}/utils.sh"

# ---------------------------------------------------------------------------
# Genome — "human" (GRCh38) or "mouse" (GRCm39)
# ---------------------------------------------------------------------------
GENOME="human"

# ---------------------------------------------------------------------------
# Input
# ---------------------------------------------------------------------------
FASTQ_DIR="${PROJECT_DIR}/fastq"                        # fastq/{sample_id}/*.fastq.gz
SAMPLE_SHEET="${PIPELINE_DIR}/sample_sheet.tsv"
SEQ_MODE="PE"                                           # "PE" or "SE"

# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------
OUTPUT_DIR="${PIPELINE_DIR}/output"
LOG_DIR="${OUTPUT_DIR}/logs"

# ---------------------------------------------------------------------------
# HPC Modules (version-pinned)
# ---------------------------------------------------------------------------
MOD_FASTQC="fastqc/0.12.1"
MOD_TRIMMOMATIC="trimmomatic/0.39"
MOD_MULTIQC="multiqc/1.14"
# Add pipeline-specific modules here

# ---------------------------------------------------------------------------
# SLURM
# ---------------------------------------------------------------------------
SLURM_PARTITION="compute"
SLURM_ACCOUNT="default"
SLURM_MAIL_USER=""                                      # optional

# Per-step resources: {STEP}_CPUS, {STEP}_MEM, {STEP}_TIME
FASTQC_CPUS=4
FASTQC_MEM="8G"
FASTQC_TIME="02:00:00"

TRIM_CPUS=8
TRIM_MEM="16G"
TRIM_TIME="04:00:00"

# ---------------------------------------------------------------------------
# Tool parameters
# ---------------------------------------------------------------------------
# Trimmomatic
TRIM_ADAPTERS="TruSeq3-PE-2.fa"                         # or TruSeq3-SE.fa, NexteraPE-PE.fa
TRIM_LEADING=3
TRIM_TRAILING=3
TRIM_SLIDINGWINDOW="4:20"
TRIM_MINLEN=36

# ---------------------------------------------------------------------------
# Visualization
# ---------------------------------------------------------------------------
GROUP_COLORS='c("control"="#377EB8", "treatment"="#E41A1C")'
