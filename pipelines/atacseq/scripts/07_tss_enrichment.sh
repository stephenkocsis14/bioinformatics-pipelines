#!/usr/bin/env bash
#SBATCH --job-name=atac_tss
set -euo pipefail

# =============================================================================
# 07_tss_enrichment.sh — TSS enrichment score calculation per sample
# Array job: one task per sample
# Uses deepTools computeMatrix reference-point around TSS and plotProfile
# to quantify enrichment of ATAC-seq signal around transcription start sites
# Usage: sbatch --array=1-N 07_tss_enrichment.sh <sample_list.txt>
# =============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"
resolve_genome

SAMPLE_LIST="${1:?Usage: $0 <sample_list.txt>}"
SAMPLE_ID=$(get_sample_from_array "${SAMPLE_LIST}")
log_step "TSS Enrichment — ${SAMPLE_ID}"

OUTDIR="${OUTPUT_DIR}/07_tss_enrichment/${SAMPLE_ID}"
DEDUP_DIR="${OUTPUT_DIR}/04_dedup/${SAMPLE_ID}"
setup_output_dirs "${OUTDIR}"
safe_module_load "${MOD_DEEPTOOLS}"
safe_module_load "${MOD_SAMTOOLS}"

INPUT_BAM="${DEDUP_DIR}/${SAMPLE_ID}_dedup.bam"
check_file_exists "${INPUT_BAM}"
check_file_exists "${GENOME_GTF}"

THREADS="${SLURM_CPUS_PER_TASK:-${TSS_CPUS}}"

# ---------------------------------------------------------------------------
# Generate a BED file of TSS positions from the GTF
# ---------------------------------------------------------------------------
TSS_BED="${OUTDIR}/${SAMPLE_ID}_tss.bed"

awk -F'\t' '$3 == "gene" {
    split($9, attrs, ";");
    gene_name = "gene";
    for (i in attrs) {
        gsub(/^ +/, "", attrs[i]);
        if (attrs[i] ~ /^gene_name/) {
            split(attrs[i], gn, "\"");
            gene_name = gn[2];
        }
    }
    if ($7 == "+") {
        print $1"\t"$4-1"\t"$4"\t"gene_name"\t0\t"$7
    } else {
        print $1"\t"$5-1"\t"$5"\t"gene_name"\t0\t"$7
    }
}' "${GENOME_GTF}" | sort -k1,1 -k2,2n | uniq > "${TSS_BED}"

log_info "TSS BED generated: $(wc -l < "${TSS_BED}") sites"

# ---------------------------------------------------------------------------
# Generate bigWig for TSS enrichment computation
# ---------------------------------------------------------------------------
BIGWIG="${OUTDIR}/${SAMPLE_ID}_tss.bw"

bamCoverage \
    -b "${INPUT_BAM}" \
    -o "${BIGWIG}" \
    --binSize "${DEEPTOOLS_BIN_SIZE}" \
    --normalizeUsing "${DEEPTOOLS_NORMALIZE}" \
    -p "${THREADS}" \
    --extendReads

# ---------------------------------------------------------------------------
# Compute matrix around TSS
# ---------------------------------------------------------------------------
MATRIX="${OUTDIR}/${SAMPLE_ID}_tss_matrix.gz"

computeMatrix reference-point \
    -S "${BIGWIG}" \
    -R "${TSS_BED}" \
    --referencePoint TSS \
    --beforeRegionStartLength "${TSS_FLANK}" \
    --afterRegionStartLength "${TSS_FLANK}" \
    --binSize "${DEEPTOOLS_BIN_SIZE}" \
    --missingDataAsZero \
    -p "${THREADS}" \
    -o "${MATRIX}"

# ---------------------------------------------------------------------------
# Plot TSS enrichment profile
# ---------------------------------------------------------------------------
plotProfile \
    -m "${MATRIX}" \
    --outFileName "${OUTDIR}/${SAMPLE_ID}_tss_profile.pdf" \
    --outFileNameData "${OUTDIR}/${SAMPLE_ID}_tss_profile_data.tab" \
    --plotTitle "TSS Enrichment - ${SAMPLE_ID}" \
    --refPointLabel "TSS" \
    --samplesLabel "${SAMPLE_ID}" \
    --perGroup

plotHeatmap \
    -m "${MATRIX}" \
    --outFileName "${OUTDIR}/${SAMPLE_ID}_tss_heatmap.pdf" \
    --colorMap "RdYlBu_r" \
    --refPointLabel "TSS" \
    --samplesLabel "${SAMPLE_ID}"

# ---------------------------------------------------------------------------
# Compute TSS enrichment score
# Extract signal at TSS center vs flanks from profile data
# ---------------------------------------------------------------------------
if [ -f "${OUTDIR}/${SAMPLE_ID}_tss_profile_data.tab" ]; then
    TSS_SCORE=$(awk 'NR>2 {
        n=split($0, vals, "\t");
        sum_flank=0; sum_center=0;
        flank_n=0; center_n=0;
        mid=int((n-1)/2);
        # Use first and last 10% as flanks, center 10% as TSS
        flank_size=int((n-1)*0.1);
        center_start=mid-int(flank_size/2);
        center_end=mid+int(flank_size/2);
        for(i=2; i<=n; i++) {
            if(i-1<=flank_size || i-1>=(n-1-flank_size)) {
                sum_flank+=vals[i]; flank_n++
            }
            if(i-1>=center_start && i-1<=center_end) {
                sum_center+=vals[i]; center_n++
            }
        }
        if(flank_n>0 && sum_flank>0) {
            printf "%.2f\n", (sum_center/center_n)/(sum_flank/flank_n)
        } else {
            print "NA"
        }
    }' "${OUTDIR}/${SAMPLE_ID}_tss_profile_data.tab" | head -1)

    echo -e "sample_id\ttss_enrichment_score" > "${OUTDIR}/${SAMPLE_ID}_tss_score.tsv"
    echo -e "${SAMPLE_ID}\t${TSS_SCORE}" >> "${OUTDIR}/${SAMPLE_ID}_tss_score.tsv"
    log_info "TSS Enrichment Score: ${TSS_SCORE}"
fi

log_info "TSS enrichment analysis complete for ${SAMPLE_ID}"
