#!/bin/bash
#SBATCH --job-name=RNAseq_preprocessing
#SBATCH --time=10:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --output=preprocessing_%j.out
#SBATCH --error=preprocessing_%j.err

# Paired-end RNA-seq read preprocessing and quality assessment
# fastp -> FastQC -> MultiQC

set -euo pipefail

# Software environment
module load fastp/0.23.2
module load fastqc/0.11.7

# Input arguments
if [[ $# -ne 2 ]]; then
    echo "Usage: $0 <input_directory> <output_directory>"
    exit 1
fi

INPUT_DIR="$1"
OUTPUT_DIR="$2"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

# Output directories
FASTP_REPORTS="${OUTPUT_DIR}/reports/fastp"
FASTQC_REPORTS="${OUTPUT_DIR}/reports/fastqc"
MULTIQC_REPORTS="${OUTPUT_DIR}/reports/multiqc"

mkdir -p "$OUTPUT_DIR" \
         "$FASTP_REPORTS" \
         "$FASTQC_REPORTS" \
         "$MULTIQC_REPORTS"

# Check software availability
for tool in fastp fastqc multiqc; do
    if ! command -v "$tool" >/dev/null 2>&1; then
        echo "Error: $tool is not available."
        exit 1
    fi
done

# Check input directory
if [[ ! -d "$INPUT_DIR" ]]; then
    echo "Error: Input directory does not exist."
    exit 1
fi

# Identify paired-end FASTQ files
shopt -s nullglob

READ1_FILES=("$INPUT_DIR"/*_1.fq.gz)

if [[ ${#READ1_FILES[@]} -eq 0 ]]; then
    echo "Error: No input FASTQ files found."
    exit 1
fi

# Validate paired-end inputs
for R1 in "${READ1_FILES[@]}"; do

    SAMPLE=$(basename "$R1" _1.fq.gz)
    R2="${INPUT_DIR}/${SAMPLE}_2.fq.gz"

    if [[ ! -s "$R1" || ! -s "$R2" ]]; then
        echo "Error: Missing or empty FASTQ pair for $SAMPLE"
        exit 1
    fi

done

# --------------------------------------------------
# 1. Read preprocessing using fastp
# --------------------------------------------------

echo "Starting fastp preprocessing"

FILTERED_FILES=()

for R1 in "${READ1_FILES[@]}"; do

    SAMPLE=$(basename "$R1" _1.fq.gz)
    R2="${INPUT_DIR}/${SAMPLE}_2.fq.gz"

    OUT_R1="${OUTPUT_DIR}/${SAMPLE}_1_filter.fq.gz"
    OUT_R2="${OUTPUT_DIR}/${SAMPLE}_2_filter.fq.gz"

    HTML_REPORT="${FASTP_REPORTS}/${SAMPLE}_fastp.html"
    JSON_REPORT="${FASTP_REPORTS}/${SAMPLE}_fastp.json"
    DONE_FILE="${FASTP_REPORTS}/${SAMPLE}.done"

    if [[ -f "$DONE_FILE" && \
          -s "$OUT_R1" && \
          -s "$OUT_R2" && \
          -s "$HTML_REPORT" && \
          -s "$JSON_REPORT" ]]; then

        echo "Skipping completed sample: $SAMPLE"

    else

        echo "Processing sample: $SAMPLE"

        rm -f "$DONE_FILE"

        fastp \
            --in1 "$R1" \
            --in2 "$R2" \
            --out1 "$OUT_R1" \
            --out2 "$OUT_R2" \
            --correction \
            --thread "$THREADS" \
            --html "$HTML_REPORT" \
            --json "$JSON_REPORT"

        touch "$DONE_FILE"

    fi

    FILTERED_FILES+=("$OUT_R1" "$OUT_R2")

done

echo "fastp preprocessing completed"

# --------------------------------------------------
# 2. Quality assessment of filtered reads using FastQC
# --------------------------------------------------

echo "Starting FastQC assessment"

for FASTQ in "${FILTERED_FILES[@]}"; do

    SAMPLE=$(basename "$FASTQ" .fq.gz)

    HTML_REPORT="${FASTQC_REPORTS}/${SAMPLE}_fastqc.html"
    ZIP_REPORT="${FASTQC_REPORTS}/${SAMPLE}_fastqc.zip"
    DONE_FILE="${FASTQC_REPORTS}/${SAMPLE}.done"

    if [[ -f "$DONE_FILE" && \
          -s "$HTML_REPORT" && \
          -s "$ZIP_REPORT" && \
          "$DONE_FILE" -nt "$FASTQ" ]]; then

        echo "Skipping completed FastQC: $SAMPLE"

    else

        echo "Running FastQC: $SAMPLE"

        rm -f "$DONE_FILE"

        fastqc \
            --threads "$THREADS" \
            --outdir "$FASTQC_REPORTS" \
            "$FASTQ"

        touch "$DONE_FILE"

    fi

done

echo "FastQC assessment completed"

# --------------------------------------------------
# 3. Aggregate quality metrics using MultiQC
# --------------------------------------------------

echo "Generating MultiQC report"

multiqc \
    "$FASTQC_REPORTS" \
    --module fastqc \
    --outdir "$MULTIQC_REPORTS" \
    --filename preprocessing_multiqc_report.html \
    --force

# Record software versions
{
    fastp --version
    fastqc --version
    multiqc --version
} > "${OUTPUT_DIR}/reports/software_versions.txt" 2>&1

echo "RNA-seq preprocessing completed successfully"
echo "Samples processed: ${#READ1_FILES[@]}"
echo "Output directory: $OUTPUT_DIR"
