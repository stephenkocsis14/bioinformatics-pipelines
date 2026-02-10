#!/usr/bin/env bash
# WGS Pipeline Configuration

# Project
PROJECT_NAME="wgs"
PROJECT_DIR="/path/to/project"
PIPELINE_DIR="${PROJECT_DIR}/pipelines/wgs"
LIB_DIR="${PROJECT_DIR}/lib"

source "${LIB_DIR}/genome_refs.sh"
source "${LIB_DIR}/utils.sh"

GENOME="human"

# Input
FASTQ_DIR="${PROJECT_DIR}/fastq"
SAMPLE_SHEET="${PIPELINE_DIR}/sample_sheet.tsv"
SEQ_MODE="PE"

# Output
OUTPUT_DIR="${PIPELINE_DIR}/output"
LOG_DIR="${OUTPUT_DIR}/logs"

# Modules
MOD_FASTQC="fastqc/0.12.1"
MOD_TRIMMOMATIC="trimmomatic/0.39"
MOD_BWA="bwa/0.7.18"
MOD_SAMTOOLS="samtools/1.19"
MOD_PICARD="picard/3.1.1"
MOD_GATK="gatk/4.5.0.0"
MOD_DEEPVARIANT="deepvariant/1.6.0"
MOD_STRELKA2="strelka2/2.9.10"
MOD_MANTA="manta/1.6.0"
MOD_DELLY="delly/1.2.6"
MOD_VEP="ensembl-vep/111"
MOD_ANNOVAR="annovar/2024Apr03"
MOD_BCFTOOLS="bcftools/1.19"
MOD_MULTIQC="multiqc/1.14"

# SLURM
SLURM_PARTITION="compute"
SLURM_ACCOUNT="default"
SLURM_MAIL_USER=""

# Resources per step
FASTQC_CPUS=4
FASTQC_MEM="8G"
FASTQC_TIME="02:00:00"
TRIM_CPUS=8
TRIM_MEM="16G"
TRIM_TIME="04:00:00"
ALIGN_CPUS=16
ALIGN_MEM="48G"
ALIGN_TIME="12:00:00"
DEDUP_CPUS=4
DEDUP_MEM="32G"
DEDUP_TIME="06:00:00"
BQSR_CPUS=4
BQSR_MEM="32G"
BQSR_TIME="08:00:00"
HC_CPUS=4
HC_MEM="32G"
HC_TIME="24:00:00"
DV_CPUS=16
DV_MEM="64G"
DV_TIME="24:00:00"
MUTECT2_CPUS=4
MUTECT2_MEM="32G"
MUTECT2_TIME="24:00:00"
STRELKA2_CPUS=8
STRELKA2_MEM="32G"
STRELKA2_TIME="12:00:00"
MANTA_CPUS=8
MANTA_MEM="32G"
MANTA_TIME="12:00:00"
DELLY_CPUS=4
DELLY_MEM="32G"
DELLY_TIME="12:00:00"
VEP_CPUS=4
VEP_MEM="16G"
VEP_TIME="04:00:00"
ANNOVAR_CPUS=4
ANNOVAR_MEM="16G"
ANNOVAR_TIME="04:00:00"
MULTIQC_CPUS=2
MULTIQC_MEM="8G"
MULTIQC_TIME="01:00:00"

# Trimmomatic
TRIM_ADAPTERS="TruSeq3-PE-2.fa"
TRIM_LEADING=3
TRIM_TRAILING=3
TRIM_SLIDINGWINDOW="4:20"
TRIM_MINLEN=36

# BWA
BWA_SORT_MEM="4G"

# GATK BQSR
BQSR_KNOWN_SITES=""  # auto-populated from genome_refs.sh via resolve_genome

# HaplotypeCaller
HAPLOTYPECALLER_ERC="GVCF"
VQSR_OR_HARD_FILTER="hard"
HARD_FILTER_SNP="QD < 2.0 || FS > 60.0 || MQ < 40.0 || MQRankSum < -12.5 || ReadPosRankSum < -8.0"
HARD_FILTER_INDEL="QD < 2.0 || FS > 200.0 || ReadPosRankSum < -20.0"

# DeepVariant
DEEPVARIANT_MODE="cpu"  # "cpu" or "gpu"
DEEPVARIANT_MODEL_TYPE="WGS"

# Mutect2
MUTECT2_PON=""  # panel of normals VCF path (optional)
MUTECT2_GNOMAD=""  # gnomAD allele frequencies (optional)

# Strelka2
STRELKA2_CALL_REGIONS=""  # optional BED for call regions

# VEP
VEP_SPECIES=""  # auto-populated via resolve_genome
VEP_ASSEMBLY="GRCh38"
VEP_EXTRA_FLAGS="--everything --vcf --offline --cache"

# ANNOVAR
ANNOVAR_PROTOCOL="refGene,cytoBand,exac03,avsnp150,dbnsfp42a,clinvar_20221231,gnomad30_genome"
ANNOVAR_OPERATION="g,r,f,f,f,f,f"
ANNOVAR_BUILDVER=""  # auto-populated via resolve_genome
