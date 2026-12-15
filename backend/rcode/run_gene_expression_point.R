args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 6L) {
  stop(paste(
    "Usage: Rscript run_gene_expression_point.R",
    "<workspace> <method> <gene_id> <width> <height> <base_text_size>"
  ))
}

workspace <- args[[1]]
method <- args[[2]]
gene_id <- args[[3]]
plot_width <- as.numeric(args[[4]])
plot_height <- as.numeric(args[[5]])
base_text_size <- as.numeric(args[[6]])

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("R package 'ggplot2' is required.")
}

method_dir <- file.path(workspace, "csv-files", "output", method)
merged_path <- file.path(method_dir, paste0("merged_results_", method, ".csv"))
if (!file.exists(merged_path)) {
  stop("Merged result was not found for method: ", method)
}

merged <- read.csv(merged_path, check.names = FALSE, stringsAsFactors = FALSE)
id_column <- names(merged)[1]
symbol_hits <- which(toupper(names(merged)) == "SYMBOL")
if (!length(symbol_hits)) {
  symbol_hits <- which(toupper(names(merged)) == "GENE_NAME")
}

gene_label <- gene_id
matched_row <- which(as.character(merged[[id_column]]) == gene_id)[1]
if (!is.na(matched_row) && length(symbol_hits)) {
  symbol_value <- as.character(merged[[symbol_hits[1]]][matched_row])
  if (!is.na(symbol_value) && nzchar(trimws(symbol_value))) {
    gene_label <- paste0(symbol_value, " (", gene_id, ")")
  }
}

rld_path <- file.path(method_dir, paste0("rld_", method, ".rds"))
if (file.exists(rld_path)) {
  if (!requireNamespace("DESeq2", quietly = TRUE)) {
    stop("R package 'DESeq2' is required to read rlog expression values.")
  }
  rld <- readRDS(rld_path)
  expression_matrix <- SummarizedExperiment::assay(rld)
  if (!gene_id %in% rownames(expression_matrix)) {
    stop("Gene was not found in the rlog object: ", gene_id)
  }
  expression_values <- as.numeric(expression_matrix[gene_id, ])
  sample_names <- colnames(expression_matrix)
  groups <- as.character(SummarizedExperiment::colData(rld)$condition)
  y_axis_label <- "rlog-normalized expression"
} else {
  if (is.na(matched_row)) stop("Gene was not found: ", gene_id)
  group_row <- unlist(merged[1, ], use.names = FALSE)
  sample_columns <- which(!is.na(group_row) & trimws(as.character(group_row)) != "")
  if (length(sample_columns) < 2L) {
    stop("At least two sample columns with group labels are required.")
  }
  expression_values <- suppressWarnings(
    as.numeric(as.character(unlist(merged[matched_row, sample_columns])))
  )
  sample_names <- names(merged)[sample_columns]
  groups <- as.character(group_row[sample_columns])
  y_axis_label <- "Expression"
}

plot_data <- data.frame(
  Sample = sample_names,
  Group = factor(groups, levels = unique(groups)),
  Expression = expression_values,
  stringsAsFactors = FALSE
)
plot_data <- plot_data[is.finite(plot_data$Expression), , drop = FALSE]
if (!nrow(plot_data)) stop("No finite expression values were found for: ", gene_id)

summary_data <- do.call(
  rbind,
  lapply(split(plot_data$Expression, plot_data$Group), function(values) {
    data.frame(
      Mean = mean(values),
      SEM = if (length(values) > 1L) stats::sd(values) / sqrt(length(values)) else 0,
      N = length(values)
    )
  })
)
summary_data$Group <- factor(rownames(summary_data), levels = levels(plot_data$Group))
rownames(summary_data) <- NULL

expression_range <- range(plot_data$Expression, na.rm = TRUE)
y_padding <- max(diff(expression_range) * 0.18, 0.2)
y_limits <- c(expression_range[1] - y_padding, expression_range[2] + y_padding)

point_plot <- ggplot2::ggplot(
  plot_data,
  ggplot2::aes(x = Group, y = Expression, color = Group)
) +
  ggplot2::geom_jitter(
    width = 0.08,
    height = 0,
    size = 3.2,
    shape = 21,
    fill = "white",
    stroke = 0.9
  ) +
  ggplot2::geom_errorbar(
    data = summary_data,
    ggplot2::aes(
      x = Group,
      ymin = Mean - SEM,
      ymax = Mean + SEM,
      color = Group
    ),
    inherit.aes = FALSE,
    width = 0.14,
    linewidth = 0.9
  ) +
  ggplot2::geom_point(
    data = summary_data,
    ggplot2::aes(x = Group, y = Mean, fill = Group),
    inherit.aes = FALSE,
    shape = 23,
    color = "black",
    size = 4.2,
    stroke = 0.8
  ) +
  ggplot2::scale_color_brewer(palette = "Set2") +
  ggplot2::scale_fill_brewer(palette = "Set2") +
  ggplot2::coord_cartesian(ylim = y_limits) +
  ggplot2::labs(
    title = gene_label,
    subtitle = "Diamonds show mean ± SEM; circles are individual samples",
    x = NULL,
    y = y_axis_label
  ) +
  ggplot2::theme_classic(base_size = base_text_size) +
  ggplot2::theme(
    legend.position = "none",
    plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
    plot.subtitle = ggplot2::element_text(hjust = 0.5),
    axis.text.x = ggplot2::element_text(face = "bold")
  )

output_dir <- file.path(method_dir, "gene_expression")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
safe_gene_id <- gsub("[^A-Za-z0-9_.-]+", "_", gene_id)
output_file <- file.path(output_dir, paste0("point_", safe_gene_id, ".svg"))
ggplot2::ggsave(
  output_file,
  point_plot,
  width = plot_width,
  height = plot_height,
  bg = "white"
)

write.csv(
  plot_data,
  file.path(output_dir, paste0("point_", safe_gene_id, "_values.csv")),
  row.names = FALSE
)
