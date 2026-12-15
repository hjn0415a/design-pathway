
csv_path <- "C:\\Users\\qlcsk\\Desktop\\Designpathway\\design-pathway/frontend\\data/array_matrix_file_symbol_time1_N_U.csv"
control_group <- "U"
log_transform <- "False"
limma_trend <-"False"



library(limma)
df <- read.csv(csv_path)
df[is.na(df[, 1]), 1] <- ""
rownames(df) <- df[, 1]
folder <- dirname(csv_path)
merge_key <- names(df)[1]
dir.create(file.path(folder, "output"), showWarnings = FALSE)
dir.create(file.path(folder, "output/LRT"), recursive = TRUE, showWarnings = FALSE)
# --- 그룹 / 발현 데이터 (limma_trend.R 기존 방식) ---
group_row <- unlist(df[1, ])
valid_col_indices <- which(!is.na(group_row) & group_row != "")
group <- group_row[valid_col_indices]
group_names <- unique(group)
num_groups <- length(group_names)
case_groups <- setdiff(group_names, control_group)
limma_folder_names <- c()
normalized_data <- df[-1, valid_col_indices]
clean_matrix <- matrix(as.numeric(as.matrix(normalized_data)), nrow = nrow(normalized_data))
rownames(clean_matrix) <- df[-1, 1]
colnames(clean_matrix) <- paste0("log2_", colnames(normalized_data))
if (log_transform == "False") {
  log2_data <- log2(clean_matrix + 1)
} else {
  log2_data <- clean_matrix
}
# --- limma_trend.R 방식 저장 함수 ---
save_limma_trend_results <- function(results, filtered_data, df, group_labels, out_dir, res_prefix) {
  matched_expression <- filtered_data[rownames(results), , drop = FALSE]
  df_matched <- df[rownames(results), , drop = FALSE]
  final_table <- cbind(df_matched, results, matched_expression)
  colnames(final_table)[colnames(final_table) == "logFC"]     <- "log2FoldChange"
  colnames(final_table)[colnames(final_table) == "adj.P.Val"] <- "padj"

  # limma의 2-group 비교는 t 통계를 쓰고, F-test/LRT는 F 통계를 씁니다.
  if ("t" %in% colnames(final_table)) {
    colnames(final_table)[colnames(final_table) == "t"] <- "stat"
  } else if ("F" %in% colnames(final_table)) {
    colnames(final_table)[colnames(final_table) == "F"] <- "stat"
  }

  # 통계 컬럼 6개: logFC, AveExpr, t/F, P.Value, adj.P.Val, B
  new_row <- c(rep("", ncol(df_matched) + 6), group_labels)
  final_table <- rbind(new_row, final_table)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(final_table,
            file.path(out_dir, paste0("merged_results_", res_prefix, ".csv")),
            row.names = FALSE)
}
# ===================== 2그룹 =====================
if (num_groups == 2) {
  for (cg in case_groups) {
    res_prefix <- paste0("limma_", cg, "_", control_group)
    limma_dir <- file.path(folder, "output", res_prefix)
    limma_folder_names <- c(limma_folder_names, res_prefix)
    group_design <- factor(group, levels = c(control_group, cg))
    design <- model.matrix(~ group_design)
    fit <- lmFit(log2_data, design)
    fit <- eBayes(fit, trend = limma_trend)
    results <- topTable(fit, coef = 2, number = Inf,
                        sort.by = "none", adjust.method = "BH")
    save_limma_trend_results(results, log2_data, df, group,
                             limma_dir, res_prefix)
  }
# ===================== 3그룹 이상 =====================
} else {
  # 1) control vs 각 case (DESeq2 subset Wald와 동일)
  for (cg in case_groups) {
    selected_samples <- group %in% c(control_group, cg)
    log2_subset <- log2_data[, selected_samples, drop = FALSE]
    group_subset <- group[selected_samples]
    group_design <- factor(group_subset, levels = c(control_group, cg))
    design <- model.matrix(~ group_design)
    fit <- lmFit(log2_subset, design)
    fit <- eBayes(fit, trend = limma_trend)
    results <- topTable(fit, coef = 2, number = Inf,
                        sort.by = "none", adjust.method = "BH")
    res_prefix <- paste0("limma_", cg, "_", control_group)
    limma_dir <- file.path(folder, "output", res_prefix)
    limma_folder_names <- c(limma_folder_names, res_prefix)
    save_limma_trend_results(results, log2_subset, df, group_subset,
                             limma_dir, res_prefix)
  }
  # 2) 전체 F-test (DESIGN DESeq2 LRT 대응)
  group_full <- factor(group, levels = c(control_group, case_groups))
  design_full <- model.matrix(~ group_full)
  fit_full <- lmFit(log2_data, design_full)
  fit_full <- eBayes(fit_full, trend = limma_trend)
  results_lrt <- topTable(fit_full, number = Inf,
                          sort.by = "none", adjust.method = "BH")
  save_limma_trend_results(results_lrt, log2_data, df, group,
                           file.path(folder, "output", "LRT"), "LRT")
}
# --- analysis_info.csv (DESeq2_copy.R 패턴) ---
if (num_groups == 2) {
  analysis_info <- data.frame(analysis_type = limma_folder_names)
} else {
  analysis_info <- data.frame(analysis_type = c(limma_folder_names, "LRT"))
}
write.csv(analysis_info,
          file.path(folder, "output", "analysis_info.csv"),
          row.names = FALSE)