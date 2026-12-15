

csv_path <- "C:\\Users\\qlcsk\\Desktop\\Designpathway\\design-pathway/frontend\\data\\ftest_Test.csv"
control_group <- "N"
log_transform <- "False"

library(limma)

# read input table with first row as group labels and first column as gene IDs
raw <- read.csv(csv_path, stringsAsFactors = FALSE, check.names = FALSE)
raw[is.na(raw[, 1]), 1] <- ""
rownames(raw) <- raw[, 1]

group_row <- unlist(raw[1, ])
valid_col_indices <- which(!is.na(group_row) & group_row != "")
group <- factor(group_row[valid_col_indices], levels = c(control_group, setdiff(unique(group_row[valid_col_indices]), control_group)))

normalized_data <- raw[-1, valid_col_indices]
expr_matrix <- matrix(as.numeric(as.matrix(normalized_data)), nrow = nrow(normalized_data))
rownames(expr_matrix) <- raw[-1, 1]
colnames(expr_matrix) <- colnames(normalized_data)

if (log_transform == "False") {
  log2_data <- log2(expr_matrix + 1)
} else {
  log2_data <- expr_matrix
}

# design and F-test using limma
# F-test is obtained from topTable without specifying coef when there are multiple group coefficients.
group_design <- factor(group, levels = unique(group))
design <- model.matrix(~ group_design)
fit <- lmFit(log2_data, design)
fit <- eBayes(fit, trend = FALSE)
results <- topTable(fit, number = Inf, sort.by = "none", adjust.method = "BH")

# merge original annotation with results and expression values
matched_expression <- log2_data[rownames(results), , drop = FALSE]
df_matched <- raw[rownames(results), , drop = FALSE]
final_table <- cbind(df_matched, results, matched_expression)
colnames(final_table)[colnames(final_table) == "logFC"] <- "log2FoldChange"
colnames(final_table)[colnames(final_table) == "adj.P.Val"] <- "padj"
if ("F" %in% colnames(final_table)) {
  colnames(final_table)[colnames(final_table) == "F"] <- "stat"
}

# output path
folder <- dirname(csv_path)
output_dir <- file.path(folder, "output", "limma_f_test")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(final_table, file.path(output_dir, paste0("f_test_results_", basename(tools::file_path_sans_ext(csv_path)), ".csv")), row.names = FALSE)

analysis_info <- data.frame(analysis_type = "limma_f_test")
write.csv(analysis_info, file.path(folder, "output", "analysis_info.csv"), row.names = FALSE)
