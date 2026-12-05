#!/bin/bash

# STAR genome indexing, RNA-seq alignment and quality assessment
# Reference: GRCh38, Ensembl release 99
#
# Execution modes:
#   index   - Generate STAR genome index
#   align   - Submit parallel sample alignment jobs
#   multiqc - Aggregate STAR alignment metrics
#   run     - Submit the complete workflow

set -euo pipefail

SCRIPT=$(realpath "${BASH_SOURCE[0]}")

# Software configuration
STAR_INDEX_BIN="${STAR_INDEX_BIN:-STAR}"
STAR_ALIGN_BIN="${STAR_ALIGN_BIN:-STAR}"

usage() {
    cat <<EOF
Usage:

  $0 index <fasta> <gtf> <genome_dir>

  $0 align <genome_dir> <reads_dir> <output_dir> <sample_list>

  $0 multiqc <output_dir>

  $0 run <fasta> <gtf> <genome_dir> <reads_dir> <output_dir> <sample_list>
EOF
}

check_index() {
    local genome_dir="$1"

    [[ -s "${genome_dir}/Genome" &&
       -s "${genome_dir}/SA" &&
       -s "${genome_dir}/SAindex" &&
       -s "${genome_dir}/genomeParameters.txt" ]]
}

# --------------------------------------------------
# 1. STAR genome indexing
# --------------------------------------------------

generate_index() {

    local fasta="$1"
    local gtf="$2"
    local genome_dir="$3"

    if [[ ! -s "$fasta" || ! -s "$gtf" ]]; then
        echo "Error: Reference FASTA or GTF is missing."
        exit 1
    fi

    if check_index "$genome_dir"; then
        echo "Existing STAR genome index will be reused."
        return
    fi

    mkdir -p "$genome_dir"

    echo "Generating STAR genome index"
    "$STAR_INDEX_BIN" --version

    "$STAR_INDEX_BIN" \
        --runMode genomeGenerate \
        --runThreadN "${SLURM_CPUS_PER_TASK:-23}" \
        --genomeDir "$genome_dir" \
        --genomeFastaFiles "$fasta" \
        --sjdbGTFfile "$gtf" \
        --sjdbOverhang 100

    if ! check_index "$genome_dir"; then
        echo "Error: STAR genome indexing failed."
        exit 1
    fi

    echo "Genome indexing completed."
}

# --------------------------------------------------
# 2. STAR alignment and gene quantification
# --------------------------------------------------

align_sample() {

    local genome_dir="$1"
    local reads_dir="$2"
    local output_dir="$3"
    local sample_list="$4"

    mapfile -t SAMPLES < "$sample_list"

    local task_id="${SLURM_ARRAY_TASK_ID:?Missing Slurm array task ID}"

    local sample="${SAMPLES[$task_id]:-}"

    if [[ -z "$sample" ]]; then
        echo "Error: Invalid sample identifier."
        exit 1
    fi

    if ! check_index "$genome_dir"; then
        echo "Error: STAR genome index is incomplete."
        exit 1
    fi

    mkdir -p "$output_dir"

    local r1="${reads_dir}/${sample}_1_filter.fq.gz"
    local r2="${reads_dir}/${sample}_2_filter.fq.gz"
    local prefix="${output_dir}/${sample}."
    local done_file="${output_dir}/${sample}.alignment.done"

    if [[ ! -s "$r1" || ! -s "$r2" ]]; then
        echo "Error: Missing paired-end reads for $sample"
        exit 1
    fi

    if [[ -f "$done_file" &&
          -s "${prefix}ReadsPerGene.out.tab" &&
          -s "${prefix}Log.final.out" &&
          -s "${prefix}Aligned.sortedByCoord.out.bam" ]]; then

        echo "Skipping completed sample: $sample"
        return
    fi

    rm -f "$done_file"

    echo "Aligning sample: $sample"
    "$STAR_ALIGN_BIN" --version

    "$STAR_ALIGN_BIN" \
        --runThreadN "${SLURM_CPUS_PER_TASK:-8}" \
        --genomeDir "$genome_dir" \
        --readFilesIn "$r1" "$r2" \
        --readFilesCommand zcat \
        --outSAMtype BAM SortedByCoordinate \
        --outFileNamePrefix "$prefix" \
        --quantMode GeneCounts

    if [[ ! -s "${prefix}ReadsPerGene.out.tab" ||
          ! -s "${prefix}Log.final.out" ||
          ! -s "${prefix}Aligned.sortedByCoord.out.bam" ]]; then

        echo "Error: Incomplete STAR output for $sample"
        exit 1
    fi

    touch "$done_file"

    echo "Alignment completed: $sample"
}

# --------------------------------------------------
# 3. Submit parallel alignment jobs
# --------------------------------------------------

submit_alignment() {

    local genome_dir="$1"
    local reads_dir="$2"
    local output_dir="$3"
    local sample_list="$4"
    local dependency="${5:-}"

    if [[ ! -s "$sample_list" ]]; then
        echo "Error: Sample list is missing or empty." >&2
        exit 1
    fi

    mapfile -t SAMPLES < "$sample_list"

    local n_samples="${#SAMPLES[@]}"

    if [[ "$n_samples" -eq 0 ]]; then
        echo "Error: No samples found." >&2
        exit 1
    fi

    # Validate sample identifiers and paired-end files
    declare -A seen=()

    for sample in "${SAMPLES[@]}"; do

        if [[ ! "$sample" =~ ^[A-Za-z0-9_.-]+$ ||
              "$sample" == "." || "$sample" == ".." ]]; then
            echo "Error: Invalid sample ID: $sample" >&2
            exit 1
        fi

        if [[ -n "${seen[$sample]:-}" ]]; then
            echo "Error: Duplicate sample ID: $sample" >&2
            exit 1
        fi

        seen["$sample"]=1

        if [[ ! -s "${reads_dir}/${sample}_1_filter.fq.gz" ||
              ! -s "${reads_dir}/${sample}_2_filter.fq.gz" ]]; then
            echo "Error: Missing reads for $sample" >&2
            exit 1
        fi

    done

    mkdir -p "${output_dir}/logs"

    local options=(
        --parsable
        --job-name=STAR_alignment
        --time=10:00:00
        --ntasks=1
        --cpus-per-task=8
        --mem=128G
        --array="0-$((n_samples - 1))"
        --output="${output_dir}/logs/STAR_%A_%a.out"
        --error="${output_dir}/logs/STAR_%A_%a.err"
    )

    if [[ -n "$dependency" ]]; then
        options+=(--dependency="afterok:${dependency}")
    fi

    sbatch "${options[@]}" \
        "$SCRIPT" align_worker \
        "$genome_dir" "$reads_dir" \
        "$output_dir" "$sample_list"
}

# --------------------------------------------------
# 4. Alignment quality assessment using MultiQC
# --------------------------------------------------

run_multiqc() {

    local output_dir="$1"
    local report_dir="${output_dir}/reports/multiqc"

    mkdir -p "$report_dir"

    module load mamba/latest
    source activate multiqc

    multiqc \
        "$output_dir" \
        --module star \
        --filename combined_multiqc_report.html \
        --outdir "$report_dir" \
        --force

    multiqc --version > "${report_dir}/software_version.txt"

    echo "MultiQC report generated: $report_dir"
}

# --------------------------------------------------
# 5. Workflow execution
# --------------------------------------------------

MODE="${1:-}"

if [[ -z "$MODE" ]]; then
    usage
    exit 1
fi

shift

case "$MODE" in

    index)

        [[ $# -eq 3 ]] || { usage; exit 1; }

        FASTA=$(realpath "$1")
        GTF=$(realpath "$2")
        GENOME_DIR=$(realpath -m "$3")

        mkdir -p "$GENOME_DIR"

        sbatch \
            --job-name=STAR_index \
            --time=10:00:00 \
            --ntasks=1 \
            --cpus-per-task=23 \
            --mem=128G \
            --output="${GENOME_DIR}/index_%j.out" \
            --error="${GENOME_DIR}/index_%j.err" \
            "$SCRIPT" index_worker \
            "$FASTA" "$GTF" "$GENOME_DIR"
        ;;

    index_worker)

        generate_index "$@"
        ;;

    align)

        [[ $# -eq 4 ]] || { usage; exit 1; }

        GENOME_DIR=$(realpath "$1")
        READS_DIR=$(realpath "$2")
        OUTPUT_DIR=$(realpath -m "$3")
        SAMPLE_LIST=$(realpath "$4")

        if ! check_index "$GENOME_DIR"; then
            echo "Error: STAR genome index is incomplete."
            exit 1
        fi

        submit_alignment \
            "$GENOME_DIR" "$READS_DIR" \
            "$OUTPUT_DIR" "$SAMPLE_LIST"
        ;;

    align_worker)

        align_sample "$@"
        ;;

    multiqc)

        [[ $# -eq 1 ]] || { usage; exit 1; }

        OUTPUT_DIR=$(realpath "$1")

        mkdir -p "${OUTPUT_DIR}/logs"

        sbatch \
            --job-name=STAR_MultiQC \
            --time=08:00:00 \
            --ntasks=1 \
            --cpus-per-task=1 \
            --mem=8G \
            --output="${OUTPUT_DIR}/logs/MultiQC_%j.out" \
            --error="${OUTPUT_DIR}/logs/MultiQC_%j.err" \
            "$SCRIPT" multiqc_worker "$OUTPUT_DIR"
        ;;

    multiqc_worker)

        run_multiqc "$@"
        ;;

    run)

        [[ $# -eq 6 ]] || { usage; exit 1; }

        FASTA=$(realpath "$1")
        GTF=$(realpath "$2")
        GENOME_DIR=$(realpath -m "$3")
        READS_DIR=$(realpath "$4")
        OUTPUT_DIR=$(realpath -m "$5")
        SAMPLE_LIST=$(realpath "$6")

        mkdir -p "$GENOME_DIR" "${OUTPUT_DIR}/logs"

        INDEX_JOB=""

        if check_index "$GENOME_DIR"; then

            echo "Reusing existing STAR genome index."

        else

            INDEX_JOB=$(sbatch \
                --parsable \
                --job-name=STAR_index \
                --time=10:00:00 \
                --ntasks=1 \
                --cpus-per-task=23 \
                --mem=128G \
                --output="${GENOME_DIR}/index_%j.out" \
                --error="${GENOME_DIR}/index_%j.err" \
                "$SCRIPT" index_worker \
                "$FASTA" "$GTF" "$GENOME_DIR")

            INDEX_JOB="${INDEX_JOB%%;*}"

            echo "Genome indexing job: $INDEX_JOB"

        fi

        ALIGN_JOB=$(submit_alignment \
            "$GENOME_DIR" "$READS_DIR" \
            "$OUTPUT_DIR" "$SAMPLE_LIST" "$INDEX_JOB")

        ALIGN_JOB="${ALIGN_JOB%%;*}"

        echo "Alignment array job: $ALIGN_JOB"

        MULTIQC_JOB=$(sbatch \
            --parsable \
            --dependency="afterok:${ALIGN_JOB}" \
            --job-name=STAR_MultiQC \
            --time=08:00:00 \
            --ntasks=1 \
            --cpus-per-task=1 \
            --mem=8G \
            --output="${OUTPUT_DIR}/logs/MultiQC_%j.out" \
            --error="${OUTPUT_DIR}/logs/MultiQC_%j.err" \
            "$SCRIPT" multiqc_worker "$OUTPUT_DIR")

        echo "MultiQC job: $MULTIQC_JOB"
        echo "STAR workflow submitted successfully."
        ;;

    *)

        usage
        exit 1
        ;;

esac
