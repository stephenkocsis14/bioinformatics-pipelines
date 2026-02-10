# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

Suite of 6 HPC SLURM bioinformatics pipelines (bash/R/Python) sharing a common library layer. Pipelines: bulk RNA-seq, scRNA-seq, ChIP-seq, ATAC-seq, WGS, WES. All support human (GRCh38) and mouse (GRCm39) genomes with SE/PE auto-detection.

## Architecture

### Three-layer design

1. **`lib/`** — Shared utilities sourced by all pipelines:
   - `utils.sh`: logging, sample detection from `fastq/{sample_id}/` dirs, FASTQ SE/PE detection (`_R1/_R2` or `_1/_2`), genome resolution (`"human"`/`"mouse"` → concrete paths), SLURM array-to-sample mapping
   - `genome_refs.sh`: reference paths for GRCh38/GRCm39 (configurable `BASE_REF_DIR`)
   - `slurm_utils.sh`: `submit_array_job()`, `submit_single_job()`, `extract_job_id()` for dependency chaining
   - `parse_config.R` / `parse_config.py`: parse bash `config.sh` into R named list / Python dict with `${VAR}` substitution and type coercion

2. **`pipelines/{name}/config.sh`** — Single source of truth per pipeline. Sources `lib/genome_refs.sh` and `lib/utils.sh`. Contains project paths, version-pinned HPC modules (`MOD_*`), per-step SLURM resources (`{STEP}_CPUS`, `{STEP}_MEM`, `{STEP}_TIME`), and tool parameters.

3. **`pipelines/{name}/scripts/`** — Numbered steps (`01_fastqc.sh`, `02_trim.sh`, ...) plus `run_all.sh` orchestrator. Each pipeline also has `sample_sheet.tsv` and `docs/README.md`.

### Script conventions

**Bash scripts** (per-sample array jobs):
```
#!/usr/bin/env bash → set -euo pipefail → resolve SCRIPT_DIR → source config.sh →
get_sample_from_array() → setup output dir → safe_module_load → detect_fastq_files →
run tool → log completion
```

**R scripts**: Source `parse_config.R` via `source(file.path(script_dir, "..", "..", "..", "lib", "parse_config.R"))`, access config as `cfg$PARAM_NAME`. Save plots as PDF, intermediate objects as RDS.

**Python scripts**: `sys.path.insert(0, ...)` then `from parse_config import parse_config`. Access config as `cfg['PARAM_NAME']`. Save AnnData as `.h5ad`.

### SLURM orchestration (`run_all.sh`)

Per-sample steps run as `--array=1-N` jobs. Aggregate steps run as single jobs with `--dependency=afterok:{JOB_ID}`. Job IDs are captured from `sbatch` output and chained. Some pipelines run independent downstream steps in parallel (e.g., ChIP-seq runs MACS2 and HOMER peak calling simultaneously after dedup).

### Output structure

All outputs go to `${OUTPUT_DIR}/{step_number}_{step_name}/{sample_id}/`. All intermediate files (BAMs, counts, VCFs, peaks) are preserved — no cleanup between steps.

## Key non-obvious patterns

- **SLURM array mapping**: `get_sample_from_array()` uses `sed -n "${SLURM_ARRAY_TASK_ID}p"` on `sample_list.txt` — line number = array task ID
- **Thread fallback**: Scripts use `${SLURM_CPUS_PER_TASK:-${CONFIG_CPUS}}` to work both under SLURM and interactively
- **ChIP-seq/ATAC-seq sample filtering**: `run_all.sh` generates separate IP-only sample lists for peak calling steps (not all samples are IP)
- **Config variable chaining**: `parse_config.R/py` resolve `${VAR}` references in declaration order, enabling `PIPELINE_DIR="${PROJECT_DIR}/pipelines/bulk_rnaseq"`
- **R script location**: Uses `sys.frame(1)$ofile` trick to find its own path for relative config resolution
- **WES vs WGS**: WES scripts add `-L ${INTERVALS_BED}` to all GATK commands; WES uses `--model_type=WES` for DeepVariant, `--exome` for Strelka2/Manta
- **scRNA-seq dual track**: Parallel Seurat (R) and Scanpy (Python) paths for QC, integration, and clustering
- **Multi-method DE consensus**: Bulk RNA-seq runs DESeq2 + edgeR + limma-voom and compares via Venn diagram

## When modifying scripts

- Always include `set -euo pipefail` in bash scripts
- Always source `config.sh` (which transitively sources `lib/utils.sh` and `lib/genome_refs.sh`)
- Use `log_step`, `log_info`, `log_warn`, `log_error` for logging — never bare `echo`
- Use `safe_module_load` instead of raw `module load`
- Use `detect_fastq_files` to set `FASTQ_R1`/`FASTQ_R2` — never hardcode FASTQ paths
- Use `setup_output_dirs` to create output directories
- New config parameters go in the pipeline's `config.sh` with a comment explaining the parameter
- Per-step SLURM resources follow the naming convention `{STEP}_CPUS`, `{STEP}_MEM`, `{STEP}_TIME`
- HPC modules are version-pinned as `MOD_{TOOL}="tool/version"`
- Output directories follow `{STEP_NUMBER}_{STEP_NAME}` numbering matching the script number

## Running pipelines

```bash
# Full pipeline
bash pipelines/{name}/scripts/run_all.sh

# Single step (under SLURM)
sbatch pipelines/{name}/scripts/02_trim.sh output/sample_list.txt

# Debug single sample interactively
SLURM_ARRAY_TASK_ID=3 bash pipelines/{name}/scripts/02_trim.sh output/sample_list.txt

# Test config parsing
python lib/parse_config.py pipelines/bulk_rnaseq/config.sh
Rscript -e 'source("lib/parse_config.R"); cfg <- parse_config("pipelines/bulk_rnaseq/config.sh"); print(names(cfg))'
```

## Pipeline-specific sample sheets

- **bulk_rnaseq, atacseq, scrna_seq**: `sample_id`, `group`, `replicate`
- **chipseq**: adds `ip_or_input`, `control_sample_id`, `mark`
- **wgs, wes**: adds read group columns `RGID`, `RGSM`, `RGPL`, `RGLB`, `RGPU`
