options(scipen = 999)

# =========================
# Args
# =========================

workspace <- "C:/Users/dspark/design-pathway/backend/users/e2d5b0f0-691c-11f1-b52e-0242ac120003"
method <- "wald_case_control"

# 선택: "Statistical" 또는 "TopN"
filter_mode <- "TopN"

fc_input <- "1.5,2"
pval_input <- "0.05,0.01"
topn_input <- "50,100,200"

# =========================
# Load data
# =========================

outputdir <- file.path(
  workspace,
  "csv-files/output",
  method
)

input_file <- file.path(
  outputdir,
  paste0("merged_results_", method, ".csv")
)

if (!file.exists(input_file)) {
  stop("merged_results 파일을 찾지 못했습니다: ", input_file)
}

gene_data <- read.csv(
  input_file,
  check.names = FALSE
)

colnames(gene_data) <- trimws(colnames(gene_data))

if (!all(c("log2FoldChange", "padj") %in% colnames(gene_data))) {
  stop("log2FoldChange, padj 컬럼이 필요합니다.")
}

# miRNA ID 컬럼명을 miRNA로 맞춤
if (!"miRNA" %in% colnames(gene_data)) {
  colnames(gene_data)[1] <- "miRNA"
}

# =========================
# Output path
# =========================
# 저장 경로:
# csv-files/output/<method>/miRNA_deg/<filter_mode>/<combo>/filtered_miRNA_list.csv

result_dir <- file.path(
  outputdir,
  "miRNA_deg",
  filter_mode
)

dir.create(
  result_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

combo_names <- character()

# =========================
# miRNA Filtering
# =========================

if (filter_mode == "Statistical") {
  
  fc_thresholds <- as.numeric(strsplit(fc_input, ",")[[1]])
  pval_thresholds <- as.numeric(strsplit(pval_input, ",")[[1]])
  
  for (fc_cut in fc_thresholds) {
    for (p_cut in pval_thresholds) {
      
      subset_mirna <- gene_data[
        !is.na(gene_data$log2FoldChange) &
          !is.na(gene_data$padj) &
          abs(gene_data$log2FoldChange) >= log2(fc_cut) &
          gene_data$padj < p_cut,
        ,
        drop = FALSE
      ]
      
      subset_mirna <- subset_mirna[order(subset_mirna$padj), ]
      
      combo_name <- paste0("FC", fc_cut, "_p", p_cut)
      combo_dir <- file.path(result_dir, combo_name)
      
      dir.create(
        combo_dir,
        recursive = TRUE,
        showWarnings = FALSE
      )
      
      combo_names <- c(combo_names, combo_name)
      
      write.csv(
        subset_mirna,
        file.path(combo_dir, "filtered_miRNA_list.csv"),
        row.names = FALSE
      )
      
      message(sprintf(
        "miRNA Statistical 저장 완료: %s (%d miRNAs)",
        combo_name,
        nrow(subset_mirna)
      ))
    }
  }
  
} else if (filter_mode == "TopN") {
  
  topn_values <- as.numeric(strsplit(topn_input, ",")[[1]])
  
  for (top_n in topn_values) {
    
    subset_mirna <- gene_data[
      !is.na(gene_data$padj),
      ,
      drop = FALSE
    ]
    
    subset_mirna <- subset_mirna[order(subset_mirna$padj), ]
    subset_mirna <- head(subset_mirna, top_n)
    
    combo_name <- paste0("Top", top_n, "_padj")
    combo_dir <- file.path(result_dir, combo_name)
    
    dir.create(
      combo_dir,
      recursive = TRUE,
      showWarnings = FALSE
    )
    
    combo_names <- c(combo_names, combo_name)
    
    write.csv(
      subset_mirna,
      file.path(combo_dir, "filtered_miRNA_list.csv"),
      row.names = FALSE
    )
    
    message(sprintf(
      "miRNA TopN 저장 완료: %s (%d miRNAs)",
      combo_name,
      nrow(subset_mirna)
    ))
  }
  
} else {
  
  stop("filter_mode는 'Statistical' 또는 'TopN'만 가능합니다.")
}

# =========================
# Save combo names
# =========================

write.csv(
  data.frame(combo = combo_names),
  file.path(result_dir, "combo_names.csv"),
  row.names = FALSE
)

message("Filtering 완료")