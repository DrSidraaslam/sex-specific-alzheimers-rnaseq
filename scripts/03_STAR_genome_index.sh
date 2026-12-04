#!/bin/bash

#SBATCH --job-name=STAR_index
#SBATCH --time=10:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=23
#SBATCH --mem=128G
#SBATCH --output=star_index_%j.log

# Generate STAR genome index for human GRCh38.
# Reference annotation: Ensembl release 99.
# Original STAR version: 2.7.9a.
# Original sjdbOverhang: 100.

set -euo pipefail

STAR="${STAR_BIN:-STAR}"

# Input and output paths
GENOME_FASTA="${1:?Provide reference genome FASTA}"
GTF_FILE="${2:?Provide reference GTF annotation}"
GENOME_DIR="${3:?Provide genome index output directory}"

THREADS="${SLURM_CPUS_PER_TASK:-23}"

mkdir -p "$GENOME_DIR"

# Generate genome index
"$STAR" \
    --runThreadN "$THREADS" \
    --runMode genomeGenerate \
    --genomeDir "$GENOME_DIR" \
    --genomeFastaFiles "$GENOME_FASTA" \
    --sjdbGTFfile "$GTF_FILE" \
    --sjdbOverhang 100

echo "STAR genome index generation completed."
