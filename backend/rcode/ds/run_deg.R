args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 4) {
  stop("Usage: Rscript run_deg.R <csv_path> <fc_input> <pval_input> <result_dir>")
}
options(scipen = 999) # 지수 표기 방지
workspace <- args[1]
method <- args[2]
fc_input <- args[3]
pval_input <- args[4]

sprintf(pval_input)


# 문자열을 벡터로 변환
fc_thresholds <- as.numeric(strsplit(fc_input, ",")[[1]])
pval_thresholds <- as.numeric(strsplit(pval_input, ",")[[1]])

#sprintf("%g", pval_thresholds[3])

# 데이터 읽기
outputdir <- file.path(workspace, "csv-files/output", method)
result_dir <- file.path(workspace, "csv-files/output", method, "deg" )
gene_data <- read.csv(file.path(outputdir, paste0("merged_results_", method, ".csv")))


# 결과 디렉토리 생성

combo_names <- character()

# FC와 p-value 조합별로 필터링 및 저장
for (fc_cut in fc_thresholds) {
  for (p_cut in pval_thresholds) {
    # 필터링
    subset_genes <- gene_data[
      !is.na(gene_data$log2FoldChange) & !is.na(gene_data$padj) &
      abs(gene_data$log2FoldChange) >= log2(fc_cut) &
        gene_data$padj < p_cut,
      , drop = FALSE
    ]
    
    # 디렉토리 이름 및 생성
    
    combo_name <- paste0("FC", fc_cut, "_p", p_cut)

    sprintf(combo_name, "FC%s_p%s", fc_cut, p_cut)

    combo_dir <- file.path(result_dir, combo_name)
    if (!dir.exists(combo_dir)) dir.create(combo_dir, recursive = TRUE)
    
    combo_names <- c(combo_names, combo_name)
    
    # CSV 저장
    write.csv(subset_genes,
              file = file.path(combo_dir, "filtered_gene_list.csv"),
              row.names = FALSE)
    
    message(sprintf("저장 완료: FC >= %.2f, pvalue <= %.3f (%d genes)",
                    fc_cut, p_cut, nrow(subset_genes)))
  }
}

# combo 이름 목록 저장
write.csv(data.frame(combo = combo_names),
          file = file.path(result_dir, "combo_names.csv"), row.names = FALSE)