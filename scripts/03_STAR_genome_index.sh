#!/bin/bash

#SBATCH --job-name=STAR_index
#SBATCH --time=10:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --output=star_index_%j.log

# Generate a STAR genome index using the reference
# genome FASTA and corresponding GTF annotation.

set -euo pipefail

STAR="${STAR_BIN:-STAR}"

GENOME_FASTA="${1:?Provide reference genome FASTA}"
GTF_FILE="${2:?Provide GTF annotation file}"
GENOME_DIR="${3:?Provide genome index output directory}"
SJDB_OVERHANG="${4:?Provide sjdbOverhang value}"

THREADS="${SLURM_CPUS_PER_TASK:-8}"

mkdir -p "$GENOME_DIR"

"$STAR" \
    --runThreadN "$THREADS" \
    --runMode genomeGenerate \
    --genomeDir "$GENOME_DIR" \
    --genomeFastaFiles "$GENOME_FASTA" \
    --sjdbGTFfile "$GTF_FILE" \
    --sjdbOverhang "$SJDB_OVERHANG"

echo "STAR genome index generation completed."
