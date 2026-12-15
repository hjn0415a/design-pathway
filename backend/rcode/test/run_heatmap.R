args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 9) {
  stop(paste0(
    "Usage: Rscript run_heatmap.R \\\n",
    " <workspace> <method> <width> <height> \\\n",
    " <top_n_genes> <color_low> \\\n",
    " <color_high> <fontsize_row> <fontsize_col>"))
}

workspace <- "C:\\Users\\qlcsk\\Desktop\\Designpathway\\design-pathway/backend\\users\\27d59402-ab5a-11f1-b319-0242ac120002"
method <- "wald_case_control"
width <- 10
height <- 10
top_n_genes <- 100

# 고급 디자인 옵션
color_low <- "#6699E0"#ds
color_high <- "#E06666" #ds
fontsize_row <- 6 #ds gene 이름 글자 크기
fontsize_col <- 6 #ds sample 이름 글자 크기

library(pheatmap)
library(DESeq2)

csvdir<- file.path(workspace,"csv-files/output", method)
outputdir <- file.path(workspace,"csv-files/output", method, "heatmap")

if (file.exists(file.path(csvdir, paste0("rld_", method, ".rds")))) {
  rld <- readRDS(file.path(csvdir, paste0("rld_", method, ".rds")))

merged_results <- read.csv(file.path(csvdir, paste0("merged_results_", method, ".csv")))
res <- readRDS(file.path(csvdir, paste0("res_", method, ".rds")))

# ... (상단 데이터 로드 부분은 동일) ...

res_df <- as.data.frame(res)
# padj 기준 상위 유전자 추출
top_indices <- order(res_df$padj)[1:top_n_genes]
top_ids <- rownames(res_df)[top_indices]

# 첫 번째 열의 ID로 매칭하여 발현행렬과 같은 순서로 라벨 준비
top_data <- merged_results[match(top_ids, merged_results[[1]]), , drop = FALSE]
annotation_col <- data.frame(
  Condition = colData(rld)$condition,
  row.names = colnames(rld)
)
top_labels <- top_ids
plot_matrix <-assay(rld)[top_ids, ]

} else {
  merged_results <- read.csv(file.path(csvdir, paste0("merged_results_", method, ".csv")))
  group_row <- unlist(merged_results[1, ])
  valid_col_indices <- which(!is.na(group_row) & group_row != "")
  
  
  data_body <-merged_results[-1,]
  data_body <- data_body[order(data_body$padj), ]
  top_data <- data_body[1:top_n_genes, ]

  plot_matrix <-top_data[,valid_col_indices]
  plot_matrix <- apply(plot_matrix, 2, function(x) as.numeric(as.character(x)))
  annotation_col <- data.frame(
    Condition = group_row[valid_col_indices],
    row.names = colnames(plot_matrix)
  )

  top_labels <- as.character(top_data[[1]])
}

# 기본 ID를 표시하되, 유효한 SYMBOL이 있는 행만 대체
if ("SYMBOL" %in% names(top_data)) {
  symbols <- as.character(top_data$SYMBOL)
  has_symbol <- !is.na(symbols) & trimws(symbols) != ""
  top_labels[has_symbol] <- symbols[has_symbol]
}

outfile <- file.path(outputdir, paste0("heatmap_", method, "_top", top_n_genes, ".svg"))

# 저장 부분
svg(outfile, width = width, height = height)
pheatmap(plot_matrix, 
         scale = "row",
         show_rownames = TRUE,
         labels_row = top_labels,
         annotation_col = annotation_col,
         color = colorRampPalette(c(color_low, "white", color_high))(100),
         fontsize_row = fontsize_row, #ds
         fontsize_col = fontsize_col, #ds
         main = paste0("Top ", top_n_genes, " genes by padj"))
dev.off()
