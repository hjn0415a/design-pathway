
workspace <- "C:\\Users\\qlcsk\\Desktop\\Designpathway\\design-pathway/backend\\\\users\\\\5f69cc58-3f7b-11f1-8936-0242ac120002"
method <- "wald_case_control"
fc_input <- "2"
pval_input <- "0.0005,0.0001"

# 문자열을 벡터로 변환"
fc_thresholds <- as.numeric(strsplit(fc_input, ",")[[1]])
pval_thresholds <- as.numeric(strsplit(pval_input, ",")[[1]])

sprintf("%g", pval_thresholds[1])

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

    message(sprintf(combo_name))
    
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