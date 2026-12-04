
#!/bin/bash

#SBATCH --job-name=fastp
#SBATCH --time=10:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --output=fastp_%j.log

# Paired-end RNA-seq read preprocessing using fastp.
# Default filtering parameters with base correction enabled.
# Generate sample-specific HTML and JSON quality reports.

set -euo pipefail

module load fastp/0.23.2

# Input and output directories
INPUT_DIR="${1:?Provide raw FASTQ directory}"
OUTPUT_DIR="${2:?Provide output directory}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

mkdir -p "$OUTPUT_DIR/reports"

# Identify paired-end FASTQ files
shopt -s nullglob
files=("$INPUT_DIR"/*_1.fq.gz)

if [ "${#files[@]}" -eq 0 ]; then
    echo "ERROR: No FASTQ files found."
    exit 1
fi

# Process each sample
for file in "${files[@]}"; do

    name=$(basename "$file" _1.fq.gz)

    R1="$INPUT_DIR/${name}_1.fq.gz"
    R2="$INPUT_DIR/${name}_2.fq.gz"

    # Verify paired-end files
    if [ ! -f "$R2" ]; then
        echo "ERROR: Missing R2 for $name"
        exit 1
    fi

    echo "Processing sample: $name"

    fastp \
        --in1 "$R1" \
        --in2 "$R2" \
        --correction \
        --out1 "$OUTPUT_DIR/${name}_1_filter.fq.gz" \
        --out2 "$OUTPUT_DIR/${name}_2_filter.fq.gz" \
        --thread "$THREADS" \
        --html "$OUTPUT_DIR/reports/${name}_fastp.html" \
        --json "$OUTPUT_DIR/reports/${name}_fastp.json"

done

echo "FASTQ preprocessing completed."

