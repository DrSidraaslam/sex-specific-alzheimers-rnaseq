#!/usr/bin/env Rscript

# Generate an unstranded gene count matrix from STAR outputs.
#
# Usage:
# Rscript scripts/03_create_count_matrix.R <alignment_dir> <output_dir>

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 2L) {
  stop(
    "Usage: Rscript scripts/03_create_count_matrix.R ",
    "<alignment_dir> <output_dir>"
  )
}

alignment_dir <- normalizePath(args[1], mustWork = TRUE)
output_dir <- args[2]

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# --------------------------------------------------
# 1. Identify STAR gene count files
# --------------------------------------------------

count_files <- sort(list.files(
  path = alignment_dir,
  pattern = "\\.ReadsPerGene\\.out\\.tab$",
  full.names = TRUE
))

if (length(count_files) == 0L) {
  stop("No STAR ReadsPerGene.out.tab files found.")
}

sample_ids <- sub(
  "\\.ReadsPerGene\\.out\\.tab$",
  "",
  basename(count_files)
)

if (anyDuplicated(sample_ids)) {
  stop("Duplicate sample identifiers detected.")
}

message("Number of samples: ", length(sample_ids))

# --------------------------------------------------
# 2. Extract unstranded gene counts
# --------------------------------------------------

read_star_counts <- function(file) {

  tab <- read.delim(
    file,
    header = FALSE,
    sep = "\t",
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = ""
  )

  if (ncol(tab) != 4L) {
    stop("Unexpected STAR count file format: ", file)
  }

  # Remove STAR summary statistics
  tab <- tab[!grepl("^N_", tab[[1]]), , drop = FALSE]

  gene_ids <- tab[[1]]
  counts <- tab[[2]]

  if (anyDuplicated(gene_ids)) {
    stop("Duplicate gene identifiers in: ", file)
  }

  if (!is.numeric(counts) ||
      any(!is.finite(counts)) ||
      any(counts < 0) ||
      any(counts != floor(counts))) {
    stop("Invalid raw counts in: ", file)
  }

  list(
    gene_ids = gene_ids,
    counts = counts
  )
}

# Establish reference gene order
reference <- read_star_counts(count_files[1])

gene_ids <- reference$gene_ids

count_matrix <- matrix(
  0,
  nrow = length(gene_ids),
  ncol = length(sample_ids),
  dimnames = list(gene_ids, sample_ids)
)

# Combine samples
for (i in seq_along(count_files)) {

  message("Processing: ", sample_ids[i])

  sample_data <- read_star_counts(count_files[i])

  if (!identical(sample_data$gene_ids, gene_ids)) {
    stop(
      "Gene identifiers or gene order differ in: ",
      count_files[i]
    )
  }

  count_matrix[, i] <- sample_data$counts
}

# --------------------------------------------------
# 3. Validate the count matrix
# --------------------------------------------------

stopifnot(
  nrow(count_matrix) > 0,
  ncol(count_matrix) > 0,
  !anyDuplicated(rownames(count_matrix)),
  !anyDuplicated(colnames(count_matrix)),
  all(is.finite(count_matrix)),
  all(count_matrix >= 0)
)

# --------------------------------------------------
# 4. Export raw count matrix
# --------------------------------------------------

write.csv(
  count_matrix,
  file = file.path(
    output_dir,
    "STAR_unstranded_counts_matrix.csv"
  ),
  row.names = TRUE
)

saveRDS(
  count_matrix,
  file = file.path(
    output_dir,
    "STAR_unstranded_counts_matrix.rds"
  )
)

# Sample-level count summary
count_summary <- data.frame(
  CaseID = colnames(count_matrix),
  Assigned_gene_counts = colSums(count_matrix),
  Detected_genes = colSums(count_matrix > 0)
)

write.csv(
  count_summary,
  file = file.path(output_dir, "count_matrix_summary.csv"),
  row.names = FALSE
)

# Record software information
writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "sessionInfo_count_matrix.txt")
)

message("Count matrix generation completed.")
message("Genes: ", nrow(count_matrix))
message("Samples: ", ncol(count_matrix))
message("Output directory: ", output_dir)
