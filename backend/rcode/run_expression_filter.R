args <- commandArgs(trailingOnly = TRUE)

validation_error <- function(message) {
  cat(paste0("VALIDATION_ERROR: ", message, "\n"), file = stderr())
  quit(status = 2)
}

if (length(args) != 3) {
  validation_error(
    "Usage: Rscript run_expression_filter.R <csv_path> <min_samples> <min_count>"
  )
}

source_path <- args[[1]]
min_samples <- suppressWarnings(as.integer(args[[2]]))
min_count <- suppressWarnings(as.numeric(args[[3]]))

if (!file.exists(source_path)) {
  validation_error("The source CSV file does not exist.")
}
if (is.na(min_samples) || min_samples < 1) {
  validation_error("Minimum sample count must be at least 1.")
}
if (is.na(min_count) || !is.finite(min_count)) {
  validation_error("Minimum count must be a finite number.")
}

output_path <- file.path(dirname(source_path), paste0("filtered_", basename(source_path)))

raw_data <- tryCatch(
  read.csv(
    source_path,
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    na.strings = c("", "NA")
  ),
  error = function(error) validation_error(conditionMessage(error))
)

if (nrow(raw_data) < 2 || ncol(raw_data) < 2) {
  validation_error(
    "CSV must contain a sample-name row, a group row, and at least one gene row."
  )
}

valid_cols <- which(raw_data[1, ] != "")
sample_count <- length(valid_cols)

if (sample_count == 0) {
  validation_error("No sample columns with group information were found.")
}
if (min_samples > sample_count) {
  validation_error(sprintf(
    "Minimum sample count (%d) exceeds the number of samples (%d).",
    min_samples,
    sample_count
  ))
}

gene_rows <- raw_data[-1, , drop = FALSE]
expression <- as.data.frame(lapply(
  gene_rows[, valid_cols, drop = FALSE],
  function(column) suppressWarnings(as.numeric(as.character(column)))
))

keep <- rowSums(expression >= min_count, na.rm = TRUE) >= min_samples
filtered_df <- rbind(raw_data[1, , drop = FALSE], gene_rows[keep, , drop = FALSE])

tryCatch(
  write.table(
    filtered_df,
    file = output_path,
    sep = ",",
    row.names = FALSE,
    col.names = TRUE,
    quote = TRUE,
    na = ""
  ),
  error = function(error) stop(conditionMessage(error), call. = FALSE)
)

source_gene_count <- nrow(gene_rows)
filtered_gene_count <- sum(keep)

cat(sprintf("SAMPLE_COUNT=%d\n", sample_count))
cat(sprintf("SOURCE_GENE_COUNT=%d\n", source_gene_count))
cat(sprintf("FILTERED_GENE_COUNT=%d\n", filtered_gene_count))
cat(sprintf("REMOVED_GENE_COUNT=%d\n", source_gene_count - filtered_gene_count))
cat(sprintf("OUTPUT_PATH=%s\n", normalizePath(output_path, winslash = "/", mustWork = TRUE)))
