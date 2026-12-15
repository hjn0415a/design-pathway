args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  stop("Usage: Rscript DESeq2.R <csv_path> <control_group> <case_group>")
}

csv_path <- args[1]
control_group <- args[2]
case_group <- args[3]

library(DESeq2)


folder <- dirname(csv_path)
raw_data <- read.csv(csv_path)


dir.create(file.path(folder, "output"), showWarnings = FALSE)
dir.create(file.path(folder, "output/wald"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(folder, "output/LRT"), recursive = TRUE, showWarnings = FALSE)

analysis_info <- data.frame(
  analysis_type = c("wald", "LRT"),
  row.names = NULL
)


write.csv(analysis_info, 
          file.path(folder, "output/analysis_info.csv"), 
          row.names = FALSE)

valid_cols <- which(raw_data[1, ] != "")
countdata <- raw_data[-1, valid_cols]  # 2번째 행부터, Gene.Symbol 제외
countdata <- as.data.frame(lapply(countdata, as.numeric))
# 행 이름 설정
rownames(countdata) <- raw_data[-1, 1]

# colData 생성
colData <- data.frame(
  condition = factor(unlist(raw_data[1, valid_cols])),
  row.names = colnames(countdata)
)


dds <- DESeqDataSetFromMatrix(countData = countdata,
                              colData = colData,
                              design =~condition)
keep <- rowSums(counts(dds) >= 10) >= 3
dds_filter <- dds[keep,]

#--------------------------------------wald---------------------------------------------
dds_wald <- DESeq(dds_filter)
res_wald <- results(dds_wald, contrast = c("condition",case_group,control_group))
saveRDS(res_wald, file.path(folder,"output/wald/", "res_wald.rds"))
res_wald_df <-as.data.frame(res_wald)
res_wald_df$Gene.Symbol = rownames(res_wald_df)

merged_results_wald <-merge(raw_data,res_wald_df,
                       by.x = "Gene.Symbol",
                       by.y = "Gene.Symbol",
                       all.y= TRUE)

rld_wald <- rlog(dds_wald, blind =FALSE)

write.csv(merged_results_wald, 
          file.path(folder,"output/wald/" ,"merged_results_wald.csv"), 
          row.names = FALSE)

saveRDS(rld_wald, file.path(folder,"output/wald/", "rld_wald.rds"))
#----------------------------------------LRT----------------------
dds_LRT <- DESeq(dds_filter, test = "LRT", reduced=~1)
res_LRT <- results(dds_LRT)
saveRDS(res_LRT, file.path(folder,"output/LRT/", "res_LRT.rds"))

res_LRT_df <-as.data.frame(res_LRT)

res_LRT_df$Gene.Symbol = rownames(res_LRT_df)

merged_results_LRT <-merge(raw_data,res_LRT_df,
                       by.x = "Gene.Symbol",
                       by.y = "Gene.Symbol",
                       all.y= TRUE)

write.csv(merged_results_LRT, 
          file.path(folder,"output/LRT/" ,"merged_results_LRT.csv"), 
          row.names = FALSE)

rld_LRT <- rlog(dds_LRT, blind =FALSE)



saveRDS(rld_LRT, file.path(folder,"output/LRT/", "rld_LRT.rds"))


