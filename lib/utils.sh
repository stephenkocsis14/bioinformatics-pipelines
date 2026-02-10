#!/usr/bin/env bash
# =============================================================================
# utils.sh — Shared utility functions for all bioinformatics pipelines
# Source this file in pipeline scripts: source "${LIB_DIR}/utils.sh"
# =============================================================================

# ---------------------------------------------------------------------------
# Logging
# ---------------------------------------------------------------------------
log_info()  { echo "[$(date '+%Y-%m-%d %H:%M:%S')] [INFO]  $*"; }
log_warn()  { echo "[$(date '+%Y-%m-%d %H:%M:%S')] [WARN]  $*" >&2; }
log_error() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] [ERROR] $*" >&2; }
log_step()  { echo ""; echo "======================================================================"; echo "[$(date '+%Y-%m-%d %H:%M:%S')] [STEP]  $*"; echo "======================================================================"; }

# ---------------------------------------------------------------------------
# Genome resolution
# ---------------------------------------------------------------------------
# Maps GENOME variable ("human"|"mouse") to concrete reference paths.
# Requires genome_refs.sh to be sourced first.
# Sets: GENOME_FASTA, GENOME_GTF, STAR_INDEX, BOWTIE2_INDEX, BWA_INDEX,
#       DBSNP, KNOWN_INDELS, BLACKLIST, CHROM_SIZES, CELLRANGER_REF,
#       VEP_CACHE, VEP_SPECIES, ANNOVAR_DB, ANNOVAR_BUILDVER,
#       ORG_DB, KEGG_ORG
resolve_genome() {
    local genome="${GENOME:-human}"
    case "${genome}" in
        human|Human|HUMAN|hg38|GRCh38)
            GENOME_FASTA="${HUMAN_FASTA}"
            GENOME_GTF="${HUMAN_GTF}"
            STAR_INDEX="${HUMAN_STAR_INDEX}"
            BOWTIE2_INDEX="${HUMAN_BOWTIE2_INDEX}"
            BWA_INDEX="${HUMAN_BWA_INDEX}"
            DBSNP="${HUMAN_DBSNP}"
            KNOWN_INDELS="${HUMAN_KNOWN_INDELS}"
            BLACKLIST="${HUMAN_BLACKLIST}"
            CHROM_SIZES="${HUMAN_CHROM_SIZES}"
            CELLRANGER_REF="${HUMAN_CELLRANGER_REF}"
            VEP_CACHE="${HUMAN_VEP_CACHE}"
            VEP_SPECIES="homo_sapiens"
            ANNOVAR_DB="${HUMAN_ANNOVAR_DB}"
            ANNOVAR_BUILDVER="hg38"
            ORG_DB="org.Hs.eg.db"
            KEGG_ORG="hsa"
            log_info "Genome resolved: Human GRCh38 (hg38)"
            ;;
        mouse|Mouse|MOUSE|mm39|GRCm39)
            GENOME_FASTA="${MOUSE_FASTA}"
            GENOME_GTF="${MOUSE_GTF}"
            STAR_INDEX="${MOUSE_STAR_INDEX}"
            BOWTIE2_INDEX="${MOUSE_BOWTIE2_INDEX}"
            BWA_INDEX="${MOUSE_BWA_INDEX}"
            DBSNP="${MOUSE_DBSNP}"
            KNOWN_INDELS="${MOUSE_KNOWN_INDELS}"
            BLACKLIST="${MOUSE_BLACKLIST}"
            CHROM_SIZES="${MOUSE_CHROM_SIZES}"
            CELLRANGER_REF="${MOUSE_CELLRANGER_REF}"
            VEP_CACHE="${MOUSE_VEP_CACHE}"
            VEP_SPECIES="mus_musculus"
            ANNOVAR_DB="${MOUSE_ANNOVAR_DB}"
            ANNOVAR_BUILDVER="mm39"
            ORG_DB="org.Mm.eg.db"
            KEGG_ORG="mmu"
            log_info "Genome resolved: Mouse GRCm39 (mm39)"
            ;;
        *)
            log_error "Unknown genome: '${genome}'. Supported: human, mouse"
            exit 1
            ;;
    esac
}

# ---------------------------------------------------------------------------
# Sample detection
# ---------------------------------------------------------------------------

# Scans FASTQ_DIR for sample directories and returns sample list
# Usage: detect_samples "${FASTQ_DIR}"
detect_samples() {
    local fastq_dir="${1:?Usage: detect_samples <fastq_dir>}"
    check_dir_exists "${fastq_dir}"
    local samples=()
    for d in "${fastq_dir}"/*/; do
        [ -d "$d" ] || continue
        local sample_id
        sample_id=$(basename "$d")
        # Verify directory contains FASTQ files
        if ls "${d}"/*.fastq.gz &>/dev/null || ls "${d}"/*.fq.gz &>/dev/null || \
           ls "${d}"/*.fastq &>/dev/null || ls "${d}"/*.fq &>/dev/null; then
            samples+=("${sample_id}")
        else
            log_warn "Directory ${d} contains no FASTQ files, skipping"
        fi
    done
    if [ ${#samples[@]} -eq 0 ]; then
        log_error "No sample directories with FASTQ files found in ${fastq_dir}"
        exit 1
    fi
    printf '%s\n' "${samples[@]}"
}

# Writes sample IDs to a file for SLURM array indexing
# Usage: generate_sample_list "${FASTQ_DIR}" "${OUTPUT_DIR}/sample_list.txt"
generate_sample_list() {
    local fastq_dir="${1:?Usage: generate_sample_list <fastq_dir> <output_file>}"
    local output_file="${2:?Usage: generate_sample_list <fastq_dir> <output_file>}"
    detect_samples "${fastq_dir}" > "${output_file}"
    local n
    n=$(wc -l < "${output_file}" | tr -d ' ')
    log_info "Generated sample list: ${output_file} (${n} samples)"
    echo "${n}"
}

# Maps SLURM_ARRAY_TASK_ID to a sample ID from sample_list.txt
# Usage: SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
get_sample_from_array() {
    local sample_list="${1:?Usage: get_sample_from_array <sample_list_file>}"
    local task_id="${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID not set}"
    check_file_exists "${sample_list}"
    local sample_id
    sample_id=$(sed -n "${task_id}p" "${sample_list}")
    if [ -z "${sample_id}" ]; then
        log_error "No sample found for SLURM_ARRAY_TASK_ID=${task_id} in ${sample_list}"
        exit 1
    fi
    echo "${sample_id}"
}

# ---------------------------------------------------------------------------
# FASTQ detection (SE/PE)
# ---------------------------------------------------------------------------

# Detects FASTQ files for a sample, supporting SE and PE modes.
# Sets global variables: FASTQ_R1, FASTQ_R2 (empty for SE)
# Usage: detect_fastq_files "${FASTQ_DIR}/${SAMPLE_ID}" "${SEQ_MODE}"
detect_fastq_files() {
    local sample_dir="${1:?Usage: detect_fastq_files <sample_dir> <SE|PE>}"
    local seq_mode="${2:-PE}"
    check_dir_exists "${sample_dir}"

    # Try _R1/_R2 naming first, then _1/_2
    FASTQ_R1=$(ls "${sample_dir}"/*_R1*.fastq.gz "${sample_dir}"/*_R1*.fq.gz \
                  "${sample_dir}"/*_1.fastq.gz "${sample_dir}"/*_1.fq.gz 2>/dev/null | head -1)

    if [ -z "${FASTQ_R1}" ]; then
        # Fallback: any FASTQ in directory (SE mode)
        FASTQ_R1=$(ls "${sample_dir}"/*.fastq.gz "${sample_dir}"/*.fq.gz 2>/dev/null | head -1)
    fi

    if [ -z "${FASTQ_R1}" ]; then
        log_error "No FASTQ files found in ${sample_dir}"
        exit 1
    fi

    FASTQ_R2=""
    if [ "${seq_mode}" = "PE" ]; then
        # Derive R2 from R1 filename
        FASTQ_R2=$(echo "${FASTQ_R1}" | sed 's/_R1/_R2/g; s/_1\.fastq/_2.fastq/g; s/_1\.fq/_2.fq/g')
        if [ ! -f "${FASTQ_R2}" ]; then
            log_warn "PE mode but R2 file not found: ${FASTQ_R2}. Falling back to SE mode."
            FASTQ_R2=""
        fi
    fi

    log_info "FASTQ R1: ${FASTQ_R1}"
    [ -n "${FASTQ_R2}" ] && log_info "FASTQ R2: ${FASTQ_R2}"
}

# ---------------------------------------------------------------------------
# Directory and file utilities
# ---------------------------------------------------------------------------

# Creates output directories for a pipeline step
# Usage: setup_output_dirs "${OUTPUT_DIR}/01_fastqc" "${OUTPUT_DIR}/logs"
setup_output_dirs() {
    for dir in "$@"; do
        mkdir -p "${dir}"
        log_info "Directory ready: ${dir}"
    done
}

# Check that a file exists, exit with error if not
check_file_exists() {
    local filepath="${1:?Usage: check_file_exists <filepath>}"
    if [ ! -f "${filepath}" ]; then
        log_error "Required file not found: ${filepath}"
        exit 1
    fi
}

# Check that a directory exists, exit with error if not
check_dir_exists() {
    local dirpath="${1:?Usage: check_dir_exists <dirpath>}"
    if [ ! -d "${dirpath}" ]; then
        log_error "Required directory not found: ${dirpath}"
        exit 1
    fi
}

# Safe module load with error checking
safe_module_load() {
    local module_name="${1:?Usage: safe_module_load <module_name>}"
    log_info "Loading module: ${module_name}"
    if ! module load "${module_name}" 2>/dev/null; then
        log_error "Failed to load module: ${module_name}"
        exit 1
    fi
}
