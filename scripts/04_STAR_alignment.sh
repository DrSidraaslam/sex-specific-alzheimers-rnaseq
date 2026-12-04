#!/bin/bash
#SBATCH --job-name=STAR_alignment
#SBATCH --time=10:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --output=star_%A_%a.out
#SBATCH --error=star_%A_%a.err

# Paired-end RNA-seq alignment using STAR v2.7.11a.
# Generate coordinate-sorted BAM files and raw gene counts.
# Process one sample per Slurm array task.

set -euo pipefail

STAR="${STAR_BIN:-STAR}"

# Input and output paths
GENOME_DIR="${1:?Provide STAR genome index directory}"
READ_DIR="${2:?Provide filtered FASTQ directory}"
OUT_DIR="${3:?Provide alignment output directory}"
LIST_FILE="${4:?Provide sample list file}"

THREADS="${SLURM_CPUS_PER_TASK:-8}"

mkdir -p "$OUT_DIR"

# Load sample identifiers
mapfile -t CASES < "$LIST_FILE"

TASK_ID="${SLURM_ARRAY_TASK_ID:?Submit as a Slurm array job}"

if (( TASK_ID >= ${#CASES[@]} )); then
    echo "ERROR: Array index exceeds sample list."
    exit 1
fi

SAMPLE="${CASES[$TASK_ID]}"

# Identify paired-end FASTQ files
READ_COMMAND=()

if [[ -f "$READ_DIR/${SAMPLE}_1_filter.fq.gz" &&
      -f "$READ_DIR/${SAMPLE}_2_filter.fq.gz" ]]; then

    R1="$READ_DIR/${SAMPLE}_1_filter.fq.gz"
    R2="$READ_DIR/${SAMPLE}_2_filter.fq.gz"
    READ_COMMAND=(--readFilesCommand zcat)

elif [[ -f "$READ_DIR/${SAMPLE}_1_filter.fq" &&
        -f "$READ_DIR/${SAMPLE}_2_filter.fq" ]]; then

    R1="$READ_DIR/${SAMPLE}_1_filter.fq"
    R2="$READ_DIR/${SAMPLE}_2_filter.fq"

else
    echo "ERROR: Missing paired-end reads for $SAMPLE"
    exit 1
fi

OUT_PREFIX="$OUT_DIR/${SAMPLE}."

echo "Aligning sample: $SAMPLE"

# Alignment and gene-level quantification
"$STAR" \
    --runThreadN "$THREADS" \
    --runMode alignReads \
    --genomeDir "$GENOME_DIR" \
    --readFilesIn "$R1" "$R2" \
    "${READ_COMMAND[@]}" \
    --outSAMtype BAM SortedByCoordinate \
    --outFileNamePrefix "$OUT_PREFIX" \
    --quantMode GeneCounts

echo "Alignment completed for $SAMPLE"
