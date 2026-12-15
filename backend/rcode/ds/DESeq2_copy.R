args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 2) {
  stop("Usage: Rscript DESeq2_copy.R <csv_path> <control_group>")
}

csv_path <- args[1]
control_group <- args[2]

library(DESeq2)

folder <- dirname(csv_path)
raw_data <- read.csv(csv_path)

# 병합에 사용할 키 값 (첫 번째 행, 첫 번째 열)
merge_key <- names(raw_data)[1]

dir.create(file.path(folder, "output"), showWarnings = FALSE)
dir.create(file.path(folder, "output/LRT"), recursive = TRUE, showWarnings = FALSE)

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

# 전체 데이터로 DESeqDataSet 생성 (LRT용)
dds <- DESeqDataSetFromMatrix(countData = countdata,
                              colData = colData,
                              design =~ condition)
keep <- rowSums(counts(dds) >= 10) >= 3
dds_filter <- dds[keep,]

## Wald 분석: control 그룹을 제외한 모든 그룹에 대해 반복
group_names <- unique(colData$condition)
case_groups <- setdiff(group_names, control_group)
wald_folder_names <- c()

# 그룹 수 확인
num_groups <- length(group_names)

if (num_groups == 2) {
  # 그룹이 2개일 때는 전체 데이터로 Wald
  dds_wald <- DESeq(dds_filter)
  for (cg in case_groups) {
    res_prefix <- paste0("wald_", cg, "_", control_group)
    wald_dir <- file.path(folder, "output", res_prefix)
    dir.create(wald_dir, recursive = TRUE, showWarnings = FALSE)
    wald_folder_names <- c(wald_folder_names, res_prefix)
    
    res_wald <- results(dds_wald, contrast = c("condition", cg, control_group))
    
    saveRDS(res_wald, file.path(wald_dir, paste0("res_", res_prefix, ".rds")))
    res_wald_df <- as.data.frame(res_wald)
    res_wald_df[[merge_key]] <- rownames(res_wald_df)
    merged_results_wald <- merge(raw_data, res_wald_df,
                                 by.x = merge_key,
                                 by.y = merge_key,
                                 all.y = TRUE)
    rld_wald <- rlog(dds_wald, blind = FALSE)
    write.csv(merged_results_wald, file.path(wald_dir, paste0("merged_results_", res_prefix, ".csv")), row.names = FALSE)
    saveRDS(rld_wald, file.path(wald_dir, paste0("rld_", res_prefix, ".rds")))
  }
} else {
  # 그룹이 3개 이상일 때는 각 case 그룹에 대해 서브셋으로 Wald
  for (cg in case_groups) {
    # control과 cg의 샘플만 선택
    selected_conditions <- c(control_group, cg)
    selected_samples <- colData$condition %in% selected_conditions
    
    # 서브셋 데이터
    countdata_subset <- countdata[, selected_samples]
    colData_subset <- colData[selected_samples, , drop = FALSE]
    
    # DESeqDataSet 생성
    dds_subset <- DESeqDataSetFromMatrix(countData = countdata_subset,
                                         colData = colData_subset,
                                         design = ~ condition)
    keep_subset <- rowSums(counts(dds_subset) >= 10) >= 2  # 최소 2개 샘플
    dds_subset_filter <- dds_subset[keep_subset,]
    
    # Wald 테스트
    dds_wald <- DESeq(dds_subset_filter)
    res_wald <- results(dds_wald, contrast = c("condition", cg, control_group))
    
    res_prefix <- paste0("wald_", cg, "_", control_group)
    wald_dir <- file.path(folder, "output", res_prefix)
    dir.create(wald_dir, recursive = TRUE, showWarnings = FALSE)
    wald_folder_names <- c(wald_folder_names, res_prefix)
    
    saveRDS(res_wald, file.path(wald_dir, paste0("res_", res_prefix, ".rds")))
    res_wald_df <- as.data.frame(res_wald)
    res_wald_df[[merge_key]] <- rownames(res_wald_df)
    merged_results_wald <- merge(raw_data, res_wald_df,
                                 by.x = merge_key,
                                 by.y = merge_key,
                                 all.y = TRUE)
    rld_wald <- rlog(dds_wald, blind = FALSE)
    write.csv(merged_results_wald, file.path(wald_dir, paste0("merged_results_", res_prefix, ".csv")), row.names = FALSE)
    saveRDS(rld_wald, file.path(wald_dir, paste0("rld_", res_prefix, ".rds")))
  }
}
if (num_groups == 2){
  analysis_info <- data.frame(
  analysis_type = c(wald_folder_names),
  row.names = NULL
)
} else {
  analysis_info <- data.frame(
    analysis_type = c(wald_folder_names, "LRT"),
    row.names = NULL
  )

}
write.csv(analysis_info, file.path(folder, "output/analysis_info.csv"), row.names = FALSE)
#----------------------------------------LRT----------------------

if (num_groups > 2){
dds_LRT <- DESeq(dds_filter, test = "LRT", reduced = ~1)
res_LRT <- results(dds_LRT)
saveRDS(res_LRT, file.path(folder,"output/LRT/", "res_LRT.rds"))

res_LRT_df <- as.data.frame(res_LRT)
res_LRT_df[[merge_key]] <- rownames(res_LRT_df)

merged_results_LRT <- merge(raw_data, res_LRT_df,
                            by.x = merge_key,
                            by.y = merge_key,
                            all.y = TRUE)

write.csv(merged_results_LRT, 
          file.path(folder,"output/LRT/" ,"merged_results_LRT.csv"), 
          row.names = FALSE)

rld_LRT <- rlog(dds_LRT, blind = FALSE)

saveRDS(rld_LRT, file.path(folder,"output/LRT/", "rld_LRT.rds"))
}