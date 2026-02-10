#!/usr/bin/env bash
#SBATCH --job-name=chip_motif_meme
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

log_step "MEME-ChIP Motif Analysis"

OUTDIR="${OUTPUT_DIR}/08_motif_meme"
PEAKS_DIR="${OUTPUT_DIR}/05_peaks_macs2"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_MEME}"
safe_module_load "${MOD_BEDTOOLS}"

THREADS="${SLURM_CPUS_PER_TASK:-${MOTIF_CPUS}}"

# Determine peak file extension based on peak type
if [ "${PEAK_TYPE}" = "broad" ]; then
    PEAK_EXT="broadPeak"
else
    PEAK_EXT="narrowPeak"
fi

# Iterate over all IP samples
IP_SAMPLES=$(awk -F'\t' '$3=="IP" && NR>1 {print $1}' "${SAMPLE_SHEET}")

if [ -z "${IP_SAMPLES}" ]; then
    log_warn "No IP samples found in sample sheet, skipping MEME motif analysis"
    exit 0
fi

for SAMPLE_ID in ${IP_SAMPLES}; do
    PEAK_FILE="${PEAKS_DIR}/${SAMPLE_ID}/${SAMPLE_ID}_peaks.${PEAK_EXT}"

    if [ ! -f "${PEAK_FILE}" ]; then
        log_warn "Peak file not found for ${SAMPLE_ID}: ${PEAK_FILE}, skipping"
        continue
    fi

    MEME_OUTDIR="${OUTDIR}/${SAMPLE_ID}"
    setup_output_dirs "${MEME_OUTDIR}"

    log_info "Extracting summit-centered sequences for ${SAMPLE_ID}"

    # For narrow peaks, use summit column; for broad, use peak center
    if [ "${PEAK_TYPE}" = "narrow" ]; then
        # narrowPeak summit is in column 10 (0-based offset from start)
        SUMMIT_FILE="${PEAKS_DIR}/${SAMPLE_ID}/${SAMPLE_ID}_summits.bed"
        if [ -f "${SUMMIT_FILE}" ]; then
            # Extend summits +/- 150bp for motif discovery
            awk -v OFS='\t' '{
                start = $2 - 150;
                if (start < 0) start = 0;
                end = $2 + 150;
                print $1, start, end, $4, $5
            }' "${SUMMIT_FILE}" > "${MEME_OUTDIR}/${SAMPLE_ID}_summit_regions.bed"
        else
            # Fallback: use peak centers from narrowPeak
            awk -v OFS='\t' '{
                center = int(($2 + $3) / 2);
                start = center - 150;
                if (start < 0) start = 0;
                end = center + 150;
                print $1, start, end, $4, $5
            }' "${PEAK_FILE}" > "${MEME_OUTDIR}/${SAMPLE_ID}_summit_regions.bed"
        fi
    else
        # Broad peaks: use peak center
        awk -v OFS='\t' '{
            center = int(($2 + $3) / 2);
            start = center - 150;
            if (start < 0) start = 0;
            end = center + 150;
            print $1, start, end, $4, $5
        }' "${PEAK_FILE}" > "${MEME_OUTDIR}/${SAMPLE_ID}_summit_regions.bed"
    fi

    # Sort and limit to top peaks by score (column 5) for faster motif discovery
    sort -k5,5nr "${MEME_OUTDIR}/${SAMPLE_ID}_summit_regions.bed" | \
        head -n 500 | \
        sort -k1,1 -k2,2n > "${MEME_OUTDIR}/${SAMPLE_ID}_top_regions.bed"

    # Extract FASTA sequences
    FASTA_FILE="${MEME_OUTDIR}/${SAMPLE_ID}_peak_sequences.fa"
    bedtools getfasta \
        -fi "${GENOME_FASTA}" \
        -bed "${MEME_OUTDIR}/${SAMPLE_ID}_top_regions.bed" \
        -fo "${FASTA_FILE}" \
        -name

    check_file_exists "${FASTA_FILE}"

    # Run MEME-ChIP
    log_info "Running MEME-ChIP for ${SAMPLE_ID}"
    meme-chip \
        -oc "${MEME_OUTDIR}/meme_chip_output" \
        -meme-p "${THREADS}" \
        -meme-nmotifs "${MEME_NMOTIFS}" \
        -meme-minw "${MEME_MINW}" \
        -meme-maxw "${MEME_MAXW}" \
        -dreme-m "${MEME_NMOTIFS}" \
        "${FASTA_FILE}"

    log_info "MEME-ChIP complete for ${SAMPLE_ID}"
done

log_info "MEME-ChIP motif analysis complete for all samples"
