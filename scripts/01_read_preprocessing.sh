#!/bin/bash

#SBATCH --job-name=read_preprocessing
#SBATCH --time=10:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --output=preprocessing_%j.out
#SBATCH --error=preprocessing_%j.err

set -euo pipefail

# ============================================================
# Paired-end RNA-seq read preprocessing
#
# 1. Raw-read quality assessment (FastQC)
# 2. Adapter trimming and quality filtering (fastp)
# 3. Filtered-read quality assessment (FastQC)
# 4. Consolidated quality reporting (MultiQC)
# ============================================================

# Load software

module load fastp/0.23.2
module load fastqc/0.11.7

# Activate the MultiQC environment if required
# module load mamba/latest
# source activate multiqc

# ============================================================
# Input arguments
# ============================================================

if [[ $# -ne 2 ]]; then
    echo "Usage: $0 <raw_fastq_dir> <filtered_fastq_dir>"
    exit 1
fi

INPUT_DIR="$1"
OUTPUT_DIR="$2"

THREADS="${SLURM_CPUS_PER_TASK:-8}"

if [[ ! -d "$INPUT_DIR" ]]; then
    echo "ERROR: Input directory does not exist."
    exit 1
fi

# Verify software availability

for tool in fastqc fastp multiqc; do
    if ! command -v "$tool" >/dev/null 2>&1; then
        echo "ERROR: $tool is not available."
        exit 1
    fi
done

# ============================================================
# Output directories
# ============================================================

RAW_QC_DIR="${OUTPUT_DIR}/reports/fastqc_raw"
FASTP_DIR="${OUTPUT_DIR}/reports/fastp"
FILTERED_QC_DIR="${OUTPUT_DIR}/reports/fastqc_filtered"
MULTIQC_DIR="${OUTPUT_DIR}/reports/multiqc"
CHECKPOINT_DIR="${OUTPUT_DIR}/checkpoints"

mkdir -p \
    "$OUTPUT_DIR" \
    "$RAW_QC_DIR" \
    "$FASTP_DIR" \
    "$FILTERED_QC_DIR" \
    "$MULTIQC_DIR" \
    "$CHECKPOINT_DIR"

# ============================================================
# Record software versions
# ============================================================

{
    fastqc --version
    fastp --version
    multiqc --version
} > "${OUTPUT_DIR}/reports/software_versions.txt" 2>&1

# ============================================================
# Identify paired-end FASTQ files
# ============================================================

shopt -s nullglob

R1_FILES=("${INPUT_DIR}"/*_1.fq.gz)

if [[ ${#R1_FILES[@]} -eq 0 ]]; then
    echo "ERROR: No *_1.fq.gz files found."
    exit 1
fi

RAW_FILES=()
FILTERED_FILES=()

for R1 in "${R1_FILES[@]}"; do

    SAMPLE=$(basename "$R1" _1.fq.gz)
    R2="${INPUT_DIR}/${SAMPLE}_2.fq.gz"

    if [[ ! -s "$R1" || ! -s "$R2" ]]; then
        echo "ERROR: Missing or empty FASTQ pair: $SAMPLE"
        exit 1
    fi

    RAW_FILES+=("$R1" "$R2")

done

echo "Samples identified: ${#R1_FILES[@]}"

# ============================================================
# FastQC function with restart support
# ============================================================

run_fastqc() {

    local FASTQ="$1"
    local QC_DIR="$2"

    local BASENAME
    BASENAME=$(basename "$FASTQ" .fq.gz)

    local HTML="${QC_DIR}/${BASENAME}_fastqc.html"
    local ZIP="${QC_DIR}/${BASENAME}_fastqc.zip"

    if [[ -s "$HTML" && -s "$ZIP" &&
          "$HTML" -nt "$FASTQ" &&
          "$ZIP" -nt "$FASTQ" ]]; then

        echo "FastQC already completed: $BASENAME"

    else

        echo "Running FastQC: $BASENAME"

        fastqc \
            --threads "$THREADS" \
            --outdir "$QC_DIR" \
            "$FASTQ"

        if [[ ! -s "$HTML" || ! -s "$ZIP" ]]; then
            echo "ERROR: FastQC output missing: $BASENAME"
            exit 1
        fi

    fi
}

# ============================================================
# STEP 1: Raw-read quality assessment
# ============================================================

echo "STEP 1: Running FastQC on raw reads"

for FASTQ in "${RAW_FILES[@]}"; do

    run_fastqc "$FASTQ" "$RAW_QC_DIR"

done

# ============================================================
# STEP 2: Read preprocessing using fastp
# ============================================================

echo "STEP 2: Running fastp"

for R1 in "${R1_FILES[@]}"; do

    SAMPLE=$(basename "$R1" _1.fq.gz)

    R2="${INPUT_DIR}/${SAMPLE}_2.fq.gz"

    OUT_R1="${OUTPUT_DIR}/${SAMPLE}_1_filter.fq.gz"
    OUT_R2="${OUTPUT_DIR}/${SAMPLE}_2_filter.fq.gz"

    HTML="${FASTP_DIR}/${SAMPLE}_fastp.html"
    JSON="${FASTP_DIR}/${SAMPLE}_fastp.json"

    CHECKPOINT="${CHECKPOINT_DIR}/${SAMPLE}.fastp.done"

    if [[ -s "$OUT_R1" && -s "$OUT_R2" &&
          -s "$HTML" && -s "$JSON" &&
          -f "$CHECKPOINT" &&
          "$CHECKPOINT" -nt "$R1" &&
          "$CHECKPOINT" -nt "$R2" ]]; then

        echo "fastp already completed: $SAMPLE"

    else

        echo "Processing sample: $SAMPLE"

        rm -f "$CHECKPOINT"

        fastp \
            --in1 "$R1" \
            --in2 "$R2" \
            --out1 "$OUT_R1" \
            --out2 "$OUT_R2" \
            --correction \
            --thread "$THREADS" \
            --html "$HTML" \
            --json "$JSON"

        if [[ ! -s "$OUT_R1" || ! -s "$OUT_R2" ||
              ! -s "$HTML" || ! -s "$JSON" ]]; then

            echo "ERROR: fastp output missing: $SAMPLE"
            exit 1

        fi

        touch "$CHECKPOINT"

    fi

    FILTERED_FILES+=("$OUT_R1" "$OUT_R2")

done

# ============================================================
# STEP 3: Filtered-read quality assessment
# ============================================================

echo "STEP 3: Running FastQC on filtered reads"

for FASTQ in "${FILTERED_FILES[@]}"; do

    run_fastqc "$FASTQ" "$FILTERED_QC_DIR"

done

# ============================================================
# STEP 4: MultiQC reporting
# ============================================================

echo "STEP 4: Generating MultiQC reports"

# Raw-read quality report

multiqc \
    "$RAW_QC_DIR" \
    --module fastqc \
    --filename raw_fastqc_multiqc_report.html \
    --outdir "${MULTIQC_DIR}/raw" \
    --force

# Filtered-read quality report

multiqc \
    "$FILTERED_QC_DIR" \
    --module fastqc \
    --filename filtered_fastqc_multiqc_report.html \
    --outdir "${MULTIQC_DIR}/filtered" \
    --force

# Combined preprocessing report

multiqc \
    "$RAW_QC_DIR" \
    "$FASTP_DIR" \
    "$FILTERED_QC_DIR" \
    --module fastqc \
    --module fastp \
    --filename preprocessing_multiqc_report.html \
    --outdir "${MULTIQC_DIR}/combined" \
    --force

# ============================================================
# Completion
# ============================================================

echo "Read preprocessing completed successfully."
echo "Samples processed: ${#R1_FILES[@]}"
echo "Filtered reads: $OUTPUT_DIR"
echo "Quality reports: $MULTIQC_DIR"
echo "Completion time: $(date)"
