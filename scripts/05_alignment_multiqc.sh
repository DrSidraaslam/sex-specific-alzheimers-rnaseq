#!/bin/bash
#SBATCH --job-name=alignment_multiqc
#SBATCH --time=08:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --output=multiqc_%j.log

# Aggregate STAR alignment quality metrics across samples.
# Generate a combined report for alignment quality assessment.

set -euo pipefail

module load mamba/latest
source activate multiqc

INPUT_DIR="${1:?Provide STAR alignment directory}"
OUTPUT_DIR="${2:?Provide MultiQC output directory}"

mkdir -p "$OUTPUT_DIR"

multiqc \
    "$INPUT_DIR" \
    --module star \
    --filename combined_multiqc_report.html \
    --outdir "$OUTPUT_DIR" \
    --force

echo "Alignment quality assessment completed."
