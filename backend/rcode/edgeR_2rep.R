args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 2) {
  stop("Usage: Rscript edgeR_2rep.R <csv_path> <control_group> [method_prefix]")
}

csv_path <- args[1]
control_group <- args[2]
method_prefix <- if (length(args) >= 3 && nzchar(args[3])) paste0(args[3], "_") else ""

suppressPackageStartupMessages(library(edgeR))

folder <- dirname(csv_path)
output_root <- file.path(folder, "output")
dir.create(output_root, recursive = TRUE, showWarnings = FALSE)

# Input format: header row, followed by one group-information row, then counts.
raw_data <- read.csv(csv_path, check.names = FALSE, stringsAsFactors = FALSE)
if (ncol(raw_data) < 3 || nrow(raw_data) < 2) {
  stop("Input must contain a gene ID column, at least two sample columns, and a group-information row.")
}

gene_col <- names(raw_data)[1]
sample_names <- names(raw_data)[-1]
group_row <- trimws(as.character(raw_data[1, -1]))
# Annotation columns may contain the literal text "NA" in the group row.
# They are not samples and must not be included in the count matrix.
valid <- !is.na(group_row) & nzchar(trimws(group_row)) &
  toupper(trimws(group_row)) != "NA"

if (!all(valid)) {
  sample_names <- sample_names[valid]
  group_row <- group_row[valid]
}
if (length(sample_names) < 2) stop("At least two samples are required.")

count_rows <- raw_data[-1, c(TRUE, valid), drop = FALSE]
gene_ids <- as.character(count_rows[[1]])
count_values <- count_rows[-1]
counts <- as.matrix(as.data.frame(
  lapply(count_values, function(x) as.numeric(as.character(x))),
  check.names = FALSE
))
colnames(counts) <- sample_names

if (anyNA(counts)) stop("Count data contain non-numeric or missing values.")
if (any(counts < 0)) stop("Count data cannot contain negative values.")
if (anyDuplicated(gene_ids)) stop("Gene IDs in the first column must be unique.")
rownames(counts) <- gene_ids

groups <- factor(group_row)
if (!(control_group %in% levels(groups))) {
  stop(paste0("Control group '", control_group, "' was not found in the group-information row."))
}
if (length(levels(groups)) < 2) stop("At least two groups are required for edgeR comparison.")
if (any(table(groups) < 2)) {
  stop("edgeR_2rep requires at least two samples in every group.")
}

# Put control first so every contrast is case - control.
groups <- factor(groups, levels = c(control_group, setdiff(levels(groups), control_group)))
group_names <- levels(groups)
case_groups <- setdiff(group_names, control_group)
method_names <- character(0)

for (case_group in case_groups) {
  selected_samples <- groups %in% c(control_group, case_group)
  selected_sample_names <- sample_names[selected_samples]
  pair_groups <- droplevels(groups[selected_samples])
  pair_counts <- counts[, selected_samples, drop = FALSE]

  y <- DGEList(counts = pair_counts, group = pair_groups)
  design <- model.matrix(~ 0 + pair_groups)
  colnames(design) <- levels(pair_groups)

  keep <- filterByExpr(y, design = design)
  if (!any(keep)) stop("No genes passed edgeR expression filtering.")
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  y <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)

  tmm_counts <- cpm(y,
                    normalized.lib.sizes = TRUE,
                    log = TRUE,
                    prior.count = 2)

  contrast <- rep(0, ncol(design))
  contrast[match(case_group, colnames(design))] <- 1
  contrast[match(control_group, colnames(design))] <- -1

  qlf <- glmQLFTest(fit, contrast = contrast)
  result_table <- topTags(qlf, n = Inf, sort.by = "none")$table
  result_table[["gene_id"]] <- rownames(result_table)

  # Names below are compatible with the existing downstream result pages.
  result_table[["log2FoldChange"]] <- result_table$logFC
  names(result_table)[names(result_table) == "PValue"] <- "pvalue"
  names(result_table)[names(result_table) == "FDR"] <- "padj"
  result_table[["stat"]] <- sign(result_table$logFC) *
    -log10(pmax(result_table$pvalue, .Machine$double.xmin))

  result_table <- result_table[, c("gene_id", "log2FoldChange", "logFC", "logCPM",
                                   "F", "pvalue", "padj", "stat")]

  # Keep only genes that passed filterByExpr. Genes removed by the filter
  # otherwise appear with empty/NA statistical results in the merged table.
  kept_gene_ids <- rownames(tmm_counts)

  raw_out <- data.frame(gene_id = kept_gene_ids,
                        counts[kept_gene_ids, selected_samples, drop = FALSE],
                        check.names = FALSE)
  tmm_out <- data.frame(gene_id = kept_gene_ids,
                        tmm_counts[kept_gene_ids, , drop = FALSE],
                        check.names = FALSE)
  colnames(tmm_out)[-1] <- paste0("TMM_", selected_sample_names)

  output <- merge(raw_out, result_table, by = "gene_id", all.x = TRUE, sort = FALSE)
  output <- merge(output, tmm_out, by = "gene_id", all.x = TRUE, sort = FALSE)
  output <- output[match(kept_gene_ids, output$gene_id), ]
  names(output)[names(output) == "gene_id"] <- gene_col

  # Keep the same two-row input convention used by limma/limma-trend:
  # row 1 contains group labels beneath both raw-count and TMM sample columns.
  group_header <- rep("", ncol(output))
  names(group_header) <- names(output)
  # Keep group labels only under the log2-TMM columns. Raw count columns
  # intentionally remain blank in the metadata row.
  group_header[match(paste0("TMM_", selected_sample_names), names(output))] <-
    as.character(groups[selected_samples])
  output <- rbind(group_header, output)

  method_name <- paste0(method_prefix, "edgeR_", case_group, "_vs_", control_group)
  method_dir <- file.path(output_root, method_name)
  dir.create(method_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(output,
            file.path(method_dir, paste0("merged_results_", method_name, ".csv")),
            row.names = FALSE, na = "")
  saveRDS(qlf, file.path(method_dir, paste0("res_", method_name, ".rds")))
  method_names <- c(method_names, method_name)
}

write.csv(data.frame(analysis_type = method_names),
          file.path(output_root, "analysis_info.csv"), row.names = FALSE)
