#!/bin/bash

#SBATCH --job-name=fastqc
#SBATCH --time=10:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --output=fastqc_%j.log

# Quality assessment of filtered paired-end RNA-seq reads.
# Generate individual FastQC reports for each FASTQ file.

set -euo pipefail

module load fastqc/0.11.7

# Input and output directories
INPUT_DIR="${1:?Provide filtered FASTQ directory}"
OUTPUT_DIR="${2:?Provide FastQC output directory}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

mkdir -p "$OUTPUT_DIR"

# Identify filtered FASTQ files
shopt -s nullglob

files=(
    "$INPUT_DIR"/*_filter.fq.gz
    "$INPUT_DIR"/*_filter.fq
)

if [ "${#files[@]}" -eq 0 ]; then
    echo "ERROR: No filtered FASTQ files found."
    exit 1
fi

echo "Processing ${#files[@]} FASTQ files."

# Run FastQC
fastqc \
    --threads "$THREADS" \
    --outdir "$OUTPUT_DIR" \
    "${files[@]}"
    
# Aggregate FastQC reports across all samples
multiqc "$OUTPUT_DIR" \
    --module fastqc \
    --outdir "$OUTPUT_DIR" \
    --force

echo "FastQC and MultiQC analysis completed."
