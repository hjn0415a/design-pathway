

workspace <- "C:\\Users\\qlcsk\\Desktop\\Designpathway\\design-pathway/backend\\users\\0d7b97cc-1227-11f1-ac1b-0242ac120002"
method <- "wald_case_control"  # "wald" or "LRT"
width <- 10
height <- 20
top_n_genes <- 100
orgdb <-"org.Hs.eg.db"



library(pheatmap)
library(DESeq2 )

id_map_table <- c(
  "org.At.tair.db" = "TAIR",
  "org.Hs.eg.db"   = "ENSEMBL",
  "org.Mm.eg.db"   = "ENSEMBL",
  "org.Rn.eg.db"   = "ENSEMBL",
  "org.Dr.eg.db"   = "ENSEMBL",
  "org.Ce.eg.db"   = "WORMBASE"
)

target_id_type <- id_map_table[orgdb]

csvdir<- file.path(workspace,"csv-files/output",method)
outputdir <- file.path(workspace,"csv-files/output",method,"heatmap")



if (file.exists(file.path(csvdir, paste0("rld_", method, ".rds")))) {
  rld <- readRDS(file.path(csvdir, paste0("rld_", method, ".rds")))

merged_results <- read.csv(file.path(csvdir, paste0("merged_results_", method, ".csv")))
res <- readRDS(file.path(csvdir, paste0("res_", method, ".rds")))


# ... (상단 데이터 로드 부분은 동일) ...

res_df <- as.data.frame(res)
# padj 기준 상위 유전자 추출
top_indices <- order(res_df$padj)[1:top_n_genes]
top_ids <- rownames(res_df)[top_indices]

# merged_results에서 해당 ID들에 대응하는 SYMBOL 추출
# merged_results의 행 순서가 res와 다를 수 있으므로 match 함수 사용이 안전합니다.
top_symbols <- merged_results$SYMBOL[match(top_ids, merged_results[[target_id_type]])] 
# 만약 merged_results의 첫 번째 열이 gene_id라면: merged_results[top_indices, "SYMBOL"]
annotation_col <- data.frame(
  Condition = colData(rld)$condition,
  row.names = colnames(rld)
)
# 만약 SYMBOL이 비어있거나(NA) 없는 경우를 대비해 ID를 백업으로 사용
top_labels <- ifelse(is.na(top_symbols) | top_symbols == "", top_ids, top_symbols)
plot_matrix <-assay(rld)[top_ids, ]




} else{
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
  top_labels <- ifelse(is.na(top_data$SYMBOL) | top_data$SYMBOL == "", 
                       as.character(top_data[[target_id_type]]), 
                       as.character(top_data$SYMBOL))
  
  
}

#--------------------------------deseq2결과를  내가 직접 그리기---------------------------------------
rld <- readRDS(file.path(csvdir, paste0("rld_", method, ".rds")))



rlog_matrix <- assay(rld)
rlog_df <- as.data.frame(rlog_matrix)


group_row <- c("control","control","control","case","case","case")

plot_matrix <-rlog_df[top_ids,]
plot_matrix <- apply(plot_matrix, 2, function(x) as.numeric(as.character(x)))



annotation_col <- data.frame(
  Condition = group_row,
  row.names = colnames(plot_matrix)
)
top_labels <- as.character(top_ids)


#-------------------------------- 내가 직접 그리기---------------------------------------

outfile <- file.path(outputdir, paste0("heatmap_", method, "_top", top_n_genes, ".svg")) 
# 저장 부분
svg(outfile, width = width, height = height)
pheatmap(plot_matrix, 
         scale = "row",
         show_rownames = TRUE,
         labels_row = top_labels,  # 이 부분이 핵심입니다!
         annotation_col = annotation_col,
         fontsize_row = 6,
         color = colorRampPalette(c("#6699e0", "white", "#e06666"))(100),
         main = paste0("Top ", top_n_genes, " genes by padj"))
dev.off()
