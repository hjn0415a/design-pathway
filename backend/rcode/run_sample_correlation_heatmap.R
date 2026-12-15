args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 8L) {
  stop(paste(
    "Usage: Rscript run_sample_correlation_heatmap.R",
    "<workspace> <method> <width> <height> <correlation_method>",
    "<color_low> <color_high> <fontsize>"
  ))
}

workspace <- args[[1]]
method <- args[[2]]
plot_width <- as.numeric(args[[3]])
plot_height <- as.numeric(args[[4]])
correlation_method <- match.arg(args[[5]], c("pearson", "spearman"))
color_low <- args[[6]]
color_high <- args[[7]]
fontsize <- as.numeric(args[[8]])

if (!requireNamespace("pheatmap", quietly = TRUE)) {
  stop("R package 'pheatmap' is required.")
}

method_dir <- file.path(workspace, "csv-files", "output", method)
output_dir <- file.path(method_dir, "sample_correlation")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

rld_path <- file.path(method_dir, paste0("rld_", method, ".rds"))
if (file.exists(rld_path)) {
  if (!requireNamespace("DESeq2", quietly = TRUE)) {
    stop("R package 'DESeq2' is required to read the transformed count data.")
  }
  rld <- readRDS(rld_path)
  expression_matrix <- SummarizedExperiment::assay(rld)
  conditions <- as.character(SummarizedExperiment::colData(rld)$condition)
  sample_names <- colnames(expression_matrix)
} else {
  merged_path <- file.path(method_dir, paste0("merged_results_", method, ".csv"))
  if (!file.exists(merged_path)) {
    stop("No rlog object or merged expression result was found for method: ", method)
  }

  merged <- read.csv(merged_path, check.names = FALSE, stringsAsFactors = FALSE)
  if (nrow(merged) < 2L) stop("The merged result does not contain expression rows.")
  group_row <- unlist(merged[1, ], use.names = FALSE)
  sample_columns <- which(!is.na(group_row) & trimws(as.character(group_row)) != "")
  if (length(sample_columns) < 2L) {
    stop("At least two sample columns with group labels are required.")
  }

  numeric_values <- lapply(merged[-1, sample_columns, drop = FALSE], function(values) {
    suppressWarnings(as.numeric(as.character(values)))
  })
  expression_matrix <- as.matrix(as.data.frame(numeric_values, check.names = FALSE))
  colnames(expression_matrix) <- names(merged)[sample_columns]
  conditions <- as.character(group_row[sample_columns])
  sample_names <- colnames(expression_matrix)
}

if (ncol(expression_matrix) < 2L) stop("At least two samples are required.")

correlation_matrix <- stats::cor(
  expression_matrix,
  method = correlation_method,
  use = "pairwise.complete.obs"
)

annotation <- data.frame(Group = conditions, row.names = sample_names)
output_file <- file.path(
  output_dir,
  paste0("sample_correlation_", method, "_", correlation_method, ".svg")
)

grDevices::svg(output_file, width = plot_width, height = plot_height)
tryCatch(
  pheatmap::pheatmap(
    correlation_matrix,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    annotation_row = annotation,
    annotation_col = annotation,
    display_numbers = TRUE,
    number_format = "%.2f",
    color = grDevices::colorRampPalette(c(color_low, "white", color_high))(100),
    border_color = "white",
    fontsize = fontsize,
    main = paste0(
      "Sample Correlation (",
      tools::toTitleCase(correlation_method),
      ")"
    )
  ),
  finally = grDevices::dev.off()
)

write.csv(
  correlation_matrix,
  file.path(
    output_dir,
    paste0("sample_correlation_", method, "_", correlation_method, ".csv")
  ),
  row.names = TRUE
)
