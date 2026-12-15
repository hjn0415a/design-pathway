options(scipen = 999)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("Expected arguments: workspace, method, fc_input, pval_input [direction] [pvalue_column]")
}

workspace <- args[1]
method <- args[2]
fc_thresholds <- as.numeric(strsplit(args[3], ",")[[1]])
pval_thresholds <- as.numeric(strsplit(args[4], ",")[[1]])
direction <- if (length(args) >= 5) args[[5]] else "all"
pvalue_column <- if (length(args) >= 6) args[[6]] else "padj"
if (!pvalue_column %in% c("padj", "pvalue")) stop("pvalue_column must be padj or pvalue.")

if (anyNA(fc_thresholds) || any(fc_thresholds <= 0)) {
  stop("Fold-change thresholds must be positive numbers.")
}
if (anyNA(pval_thresholds) || any(pval_thresholds <= 0 | pval_thresholds > 1)) {
  stop("P-value thresholds must be numbers between 0 and 1.")
}

output_dir <- file.path(workspace, "csv-files/output", method)
input_file <- file.path(output_dir, paste0("merged_results_", method, ".csv"))
if (!file.exists(input_file)) stop("Merged result not found: ", input_file)

gene_data <- read.csv(input_file, check.names = FALSE)
names(gene_data) <- trimws(names(gene_data))
if (!"log2FoldChange" %in% names(gene_data)) stop("Column log2FoldChange is required.")
if (!pvalue_column %in% names(gene_data)) {
  stop(sprintf("Required column '%s' is missing from the statistical results.", pvalue_column))
}
result_dir <- file.path(output_dir, "deg-miRNA")
background_genes <- gene_data[!is.na(gene_data$log2FoldChange) & !is.na(gene_data[[pvalue_column]]), , drop = FALSE]
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(background_genes, file.path(result_dir, paste0("background_", pvalue_column, ".csv")), row.names = FALSE)

pvalues <- background_genes[[pvalue_column]]
direction_mask <- switch(direction,
  all = rep(TRUE, nrow(background_genes)),
  up = background_genes$log2FoldChange > 0,
  down = background_genes$log2FoldChange < 0
)


# 결과 디렉토리 생성

combo_names <- character()

# FC와 p-value 조합별로 필터링 및 저장
for (fc_cut in fc_thresholds) {
  for (p_cut in pval_thresholds) {
    # 필터링
    subset_genes <- background_genes[
      direction_mask & abs(background_genes$log2FoldChange) >= log2(fc_cut) &
        pvalues < p_cut,
      , drop = FALSE
    ]

    # 디렉토리 이름 및 생성

    combo_name <- paste0("FC", fc_cut, "_p", p_cut)
    if (pvalue_column == "pvalue") combo_name <- paste0(combo_name, "_pvalue")
    if (direction != "all") combo_name <- paste0(combo_name, "_", direction)

    combo_dir <- file.path(result_dir, combo_name)
    if (!dir.exists(combo_dir)) dir.create(combo_dir, recursive = TRUE)

    combo_names <- c(combo_names, combo_name)

    # CSV 저장
    write.csv(subset_genes,
              file = file.path(combo_dir, "filtered_miRNA_list.csv"),
              row.names = FALSE)

    message(sprintf("저장 완료: FC >= %.2f, %s < %.3f (%d miRNAs)",
                    fc_cut, pvalue_column, p_cut, nrow(subset_genes)))
  }
}

# combo 이름 목록 저장
write.csv(data.frame(combo = combo_names),
          file = file.path(result_dir, "combo_names.csv"), row.names = FALSE)
