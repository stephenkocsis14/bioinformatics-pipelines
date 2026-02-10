#!/usr/bin/env bash
# =============================================================================
# genome_refs.sh — Reference genome paths for Human GRCh38 and Mouse GRCm39
# Source this file in pipeline configs: source "${LIB_DIR}/genome_refs.sh"
#
# Adjust BASE_REF_DIR to match your HPC reference data location.
# =============================================================================

BASE_REF_DIR="${BASE_REF_DIR:-/shared/references}"

# =============================================================================
# Human — GRCh38 (hg38)
# =============================================================================
HUMAN_REF_DIR="${BASE_REF_DIR}/human/GRCh38"

# Genome
HUMAN_FASTA="${HUMAN_REF_DIR}/genome/GRCh38.primary_assembly.genome.fa"
HUMAN_GTF="${HUMAN_REF_DIR}/annotation/gencode.v44.primary_assembly.annotation.gtf"

# Aligner indexes
HUMAN_STAR_INDEX="${HUMAN_REF_DIR}/indexes/STAR"
HUMAN_BOWTIE2_INDEX="${HUMAN_REF_DIR}/indexes/bowtie2/GRCh38"
HUMAN_BWA_INDEX="${HUMAN_REF_DIR}/indexes/bwa/GRCh38"

# Known sites (GATK)
HUMAN_DBSNP="${HUMAN_REF_DIR}/known_sites/dbsnp_156.hg38.vcf.gz"
HUMAN_KNOWN_INDELS="${HUMAN_REF_DIR}/known_sites/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz"

# Blacklist regions
HUMAN_BLACKLIST="${HUMAN_REF_DIR}/blacklist/hg38-blacklist.v2.bed"

# Chromosome sizes
HUMAN_CHROM_SIZES="${HUMAN_REF_DIR}/genome/GRCh38.chrom.sizes"

# Cell Ranger reference
HUMAN_CELLRANGER_REF="${HUMAN_REF_DIR}/cellranger/refdata-gex-GRCh38-2024-A"

# Variant annotation
HUMAN_VEP_CACHE="${HUMAN_REF_DIR}/vep/cache"
HUMAN_ANNOVAR_DB="${HUMAN_REF_DIR}/annovar/humandb"

# =============================================================================
# Mouse — GRCm39 (mm39)
# =============================================================================
MOUSE_REF_DIR="${BASE_REF_DIR}/mouse/GRCm39"

# Genome
MOUSE_FASTA="${MOUSE_REF_DIR}/genome/GRCm39.primary_assembly.genome.fa"
MOUSE_GTF="${MOUSE_REF_DIR}/annotation/gencode.vM33.primary_assembly.annotation.gtf"

# Aligner indexes
MOUSE_STAR_INDEX="${MOUSE_REF_DIR}/indexes/STAR"
MOUSE_BOWTIE2_INDEX="${MOUSE_REF_DIR}/indexes/bowtie2/GRCm39"
MOUSE_BWA_INDEX="${MOUSE_REF_DIR}/indexes/bwa/GRCm39"

# Known sites (GATK)
MOUSE_DBSNP="${MOUSE_REF_DIR}/known_sites/dbsnp_156.mm39.vcf.gz"
MOUSE_KNOWN_INDELS="${MOUSE_REF_DIR}/known_sites/mgp_REL2021_indels.mm39.vcf.gz"

# Blacklist regions
MOUSE_BLACKLIST="${MOUSE_REF_DIR}/blacklist/mm39-blacklist.bed"

# Chromosome sizes
MOUSE_CHROM_SIZES="${MOUSE_REF_DIR}/genome/GRCm39.chrom.sizes"

# Cell Ranger reference
MOUSE_CELLRANGER_REF="${MOUSE_REF_DIR}/cellranger/refdata-gex-GRCm39-2024-A"

# Variant annotation
MOUSE_VEP_CACHE="${MOUSE_REF_DIR}/vep/cache"
MOUSE_ANNOVAR_DB="${MOUSE_REF_DIR}/annovar/mousedb"
