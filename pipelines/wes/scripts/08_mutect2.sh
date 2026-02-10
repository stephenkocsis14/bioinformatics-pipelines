#!/usr/bin/env bash
#SBATCH --job-name=wes_mutect2
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "GATK Mutect2 — ${SAMPLE_ID}"

OUTDIR="${OUTPUT_DIR}/08_mutect2/${SAMPLE_ID}"
BQSR_DIR="${OUTPUT_DIR}/05_bqsr/${SAMPLE_ID}"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_GATK}"

INPUT_BAM="${BQSR_DIR}/${SAMPLE_ID}_recal.bam"
check_file_exists "${INPUT_BAM}"
check_file_exists "${GENOME_FASTA}"
check_file_exists "${INTERVALS_BED}"

THREADS="${SLURM_CPUS_PER_TASK:-${MUTECT2_CPUS}}"

# -------------------------------------------------------------------------
# Build Mutect2 optional arguments
# -------------------------------------------------------------------------
EXTRA_ARGS=""
if [ -n "${MUTECT2_PON}" ] && [ -f "${MUTECT2_PON}" ]; then
    EXTRA_ARGS="${EXTRA_ARGS} --panel-of-normals ${MUTECT2_PON}"
fi
if [ -n "${MUTECT2_GNOMAD}" ] && [ -f "${MUTECT2_GNOMAD}" ]; then
    EXTRA_ARGS="${EXTRA_ARGS} --germline-resource ${MUTECT2_GNOMAD}"
fi

# -------------------------------------------------------------------------
# Determine tumor/normal pairing from sample sheet
# -------------------------------------------------------------------------
GROUP=$(awk -F'\t' -v sid="${SAMPLE_ID}" '$1==sid {print $2}' "${SAMPLE_SHEET}")
RGSM=$(awk -F'\t' -v sid="${SAMPLE_ID}" '$1==sid {print $4}' "${SAMPLE_SHEET}")
RGSM="${RGSM:-${SAMPLE_ID}}"

NORMAL_ARGS=""
if [ "${GROUP}" = "tumor" ]; then
    # Find matched normal from same sample sheet (assumes paired naming convention)
    NORMAL_ID=$(awk -F'\t' '$2=="normal" {print $1; exit}' "${SAMPLE_SHEET}")
    if [ -n "${NORMAL_ID}" ]; then
        NORMAL_BAM="${OUTPUT_DIR}/05_bqsr/${NORMAL_ID}/${NORMAL_ID}_recal.bam"
        if [ -f "${NORMAL_BAM}" ]; then
            NORMAL_RGSM=$(awk -F'\t' -v sid="${NORMAL_ID}" '$1==sid {print $4}' "${SAMPLE_SHEET}")
            NORMAL_RGSM="${NORMAL_RGSM:-${NORMAL_ID}}"
            NORMAL_ARGS="-I ${NORMAL_BAM} -normal ${NORMAL_RGSM}"
            log_info "Tumor-normal mode: tumor=${RGSM}, normal=${NORMAL_RGSM}"
        else
            log_warn "Normal BAM not found: ${NORMAL_BAM}. Running in tumor-only mode."
        fi
    fi
fi

# -------------------------------------------------------------------------
# Run Mutect2 — restricted to exome intervals
# -------------------------------------------------------------------------
gatk Mutect2 \
    -I "${INPUT_BAM}" \
    ${NORMAL_ARGS} \
    -R "${GENOME_FASTA}" \
    -L "${INTERVALS_BED}" \
    --interval-padding "${INTERVAL_PADDING}" \
    --native-pair-hmm-threads "${THREADS}" \
    --f1r2-tar-gz "${OUTDIR}/${SAMPLE_ID}_f1r2.tar.gz" \
    ${EXTRA_ARGS} \
    -O "${OUTDIR}/${SAMPLE_ID}_mutect2_unfiltered.vcf.gz"

# -------------------------------------------------------------------------
# Learn read orientation model
# -------------------------------------------------------------------------
gatk LearnReadOrientationModel \
    -I "${OUTDIR}/${SAMPLE_ID}_f1r2.tar.gz" \
    -O "${OUTDIR}/${SAMPLE_ID}_read_orientation_model.tar.gz"

# -------------------------------------------------------------------------
# Get pileup summaries for contamination estimation — restricted to exome
# -------------------------------------------------------------------------
CONTAMINATION_ARGS=""
if [ -n "${MUTECT2_GNOMAD}" ] && [ -f "${MUTECT2_GNOMAD}" ]; then
    gatk GetPileupSummaries \
        -I "${INPUT_BAM}" \
        -V "${MUTECT2_GNOMAD}" \
        -L "${INTERVALS_BED}" \
        --interval-padding "${INTERVAL_PADDING}" \
        -O "${OUTDIR}/${SAMPLE_ID}_pileups.table"

    gatk CalculateContamination \
        -I "${OUTDIR}/${SAMPLE_ID}_pileups.table" \
        -O "${OUTDIR}/${SAMPLE_ID}_contamination.table" \
        --tumor-segmentation "${OUTDIR}/${SAMPLE_ID}_segments.table"

    CONTAMINATION_ARGS="--contamination-table ${OUTDIR}/${SAMPLE_ID}_contamination.table --tumor-segmentation ${OUTDIR}/${SAMPLE_ID}_segments.table"
fi

# -------------------------------------------------------------------------
# Filter Mutect2 calls
# -------------------------------------------------------------------------
gatk FilterMutectCalls \
    -V "${OUTDIR}/${SAMPLE_ID}_mutect2_unfiltered.vcf.gz" \
    -R "${GENOME_FASTA}" \
    --ob-priors "${OUTDIR}/${SAMPLE_ID}_read_orientation_model.tar.gz" \
    ${CONTAMINATION_ARGS} \
    -O "${OUTDIR}/${SAMPLE_ID}_mutect2_filtered.vcf.gz"

# Extract PASS variants
gatk SelectVariants \
    -V "${OUTDIR}/${SAMPLE_ID}_mutect2_filtered.vcf.gz" \
    -R "${GENOME_FASTA}" \
    --exclude-filtered \
    -O "${OUTDIR}/${SAMPLE_ID}_mutect2_pass.vcf.gz"

# Stats
safe_module_load "${MOD_BCFTOOLS}"
bcftools stats "${OUTDIR}/${SAMPLE_ID}_mutect2_pass.vcf.gz" > "${OUTDIR}/${SAMPLE_ID}_mutect2_stats.txt"

log_info "Mutect2 complete for ${SAMPLE_ID}"
