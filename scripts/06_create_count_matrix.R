# Generate a raw gene count matrix from STAR GeneCounts output.
# Use unstranded counts (column 2) from ReadsPerGene.out.tab.
# Remove STAR summary rows before combining samples.

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 2) {
  stop("Usage: Rscript 06_create_count_matrix.R <input_dir> <output_dir>")
}

input_dir <- args[1]
output_dir <- args[2]

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Identify STAR gene count files
files <- list.files(
  path = input_dir,
  pattern = "\\.ReadsPerGene\\.out\\.tab$",
  full.names = TRUE
)

if (length(files) == 0) {
  stop("No STAR GeneCounts files found.")
}

# Initialize count list and reference gene identifiers
counts_list <- list()
gene_ids_ref <- NULL

# Extract unstranded counts from each sample
for (file in files) {

  case_id <- sub(
    "\\.ReadsPerGene\\.out\\.tab$",
    "",
    basename(file)
  )

  message("Processing: ", case_id)

  data <- read.table(
    file,
    header = FALSE,
    sep = "\t",
    stringsAsFactors = FALSE
  )

  if (ncol(data) != 4) {
    stop("Unexpected STAR count file format: ", file)
  }

  # Remove STAR summary rows
  data <- data[!grepl("^N_", data$V1), ]

  gene_ids <- data[, 1]
  unstranded <- data[, 2]

  # Validate gene identifiers and raw counts
  if (anyDuplicated(gene_ids)) {
    stop("Duplicate gene identifiers in: ", file)
  }

  if (!is.numeric(unstranded) ||
      anyNA(unstranded) ||
      any(!is.finite(unstranded)) ||
      any(unstranded < 0) ||
      any(unstranded != floor(unstranded))) {
    stop("Invalid raw counts in: ", file)
  }

  # Ensure consistent gene identifiers across samples
  if (is.null(gene_ids_ref)) {
    gene_ids_ref <- gene_ids
  } else {
    if (!identical(gene_ids, gene_ids_ref)) {
      stop("Gene identifiers do not match: ", file)
    }
  }

  counts_list[[case_id]] <- unstranded
}

# Combine sample-level counts into a matrix
count_matrix <- do.call(cbind, counts_list)

rownames(count_matrix) <- gene_ids_ref

# Save raw count matrix
write.csv(
  count_matrix,
  file.path(output_dir, "STAR_unstranded_counts_matrix.csv")
)

saveRDS(
  count_matrix,
  file.path(output_dir, "STAR_unstranded_counts_matrix.rds")
)

# Report matrix dimensions
message("Number of genes: ", nrow(count_matrix))
message("Number of samples: ", ncol(count_matrix))
message("Count matrix generation completed.")
