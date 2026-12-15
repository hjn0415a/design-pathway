
csv_path <- "C:\\Users\\qlcsk\\Desktop\\Designpathway\\design-pathway/backend\\users\\a064891c-a75b-11f1-a341-0242ac120002\\csv-files/GSE183223_count.csv"
control_group <- "MO"
metadata_filename <- "GSE1832223.csv"
batch_effect <- nzchar(metadata_filename)

library(DESeq2)
if (batch_effect) library(limma)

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

# colData 생성 (이건 그룹정보가 들어간거임)
colData <- data.frame(
  condition = factor(unlist(raw_data[1, valid_cols])),
  row.names = colnames(countdata)
)

#일단 이 부분은 메타데이터와 카운트데이터의 순서가 달라도 상관이 없다. 알아서 맞춰줌. 그리고 coldata의 정보를 추가하는 것임

#if (batch_effect) {
metadata <- read.csv(file.path(folder, "metadata", basename(metadata_filename)), check.names = FALSE)
matched <- match(colnames(countdata), names(metadata))
if (anyNA(matched)) stop("Count and metadata sample IDs do not match.")
batch <- unlist(metadata[1, matched], use.names = FALSE)
if (any(is.na(batch) | batch == "")) stop("Batch values cannot be empty.")
colData$batch <- factor(batch)
#}

design_formula <- if (batch_effect) ~ batch + condition else ~ condition

# 전체 데이터로 DESeqDataSet 생성 (LRT용)
dds <- DESeqDataSetFromMatrix(countData = countdata,
                              colData = colData,
                              design = design_formula)
keep <- rowSums(counts(dds) >= 10) >= 3
dds_filter <- dds[keep,]


#blind=false->~ batch + condition이라면 그 설계를 알고 있는 상태 
#blind는 분산과 발현량을 계산할 때 그룹간이나 배치간의 차이를 고려할지를 결정함 true라고 한다면, batch, condition정보를 활용할 수 있음
#design = model.matrix(~ condition, colData(rld))-> batch 효과는 제거하되, condition으로 설명되는 차이는 제거하지 말고 보존하라.
make_rld <- function(dds) {
  rld <- rlog(dds, blind = FALSE)
  if (batch_effect) assay(rld) <- removeBatchEffect(
    assay(rld), batch = rld$batch,
    design = model.matrix(~ condition, colData(rld))
  )
  rld
}



add_corrected <- function(results, rld) {
  if (!batch_effect) return(results)
  corrected <- assay(rld)[match(results[[merge_key]], rownames(rld)), , drop = FALSE]
  colnames(corrected) <- paste0("batch_corrected_rlog_", colnames(corrected))
  results <- cbind(results, corrected)
  group <- results[1, , drop = FALSE]
  group[] <- NA
  group[1, colnames(corrected)] <- as.character(rld$condition)
  rbind(group, results)
}

## Wald 분석: control 그룹을 제외한 모든 그룹에 대해 반복
group_names <- unique(colData$condition)
case_groups <- setdiff(group_names, control_group)
wald_folder_names <- c()

# 그룹 수 확인
num_groups <- length(group_names)


#이 코드까지는 batcheffect가 없으면 기존 코드랑 동일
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
    rld_wald <- make_rld(dds_wald)
    merged_results_wald2 <- add_corrected(merged_results_wald, rld_wald)
    write.csv(merged_results_wald, file.path(wald_dir, paste0("merged_results_", res_prefix, ".csv")), row.names = FALSE)
    if (!batch_effect) saveRDS(rld_wald, file.path(wald_dir, paste0("rld_", res_prefix, ".rds")))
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
                                         design = design_formula)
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
    rld_wald <- make_rld(dds_wald)
    merged_results_wald2 <- add_corrected(merged_results_wald, rld_wald)
    write.csv(merged_results_wald, file.path(wald_dir, paste0("merged_results_", res_prefix, ".csv")), row.names = FALSE)
    if (!batch_effect) saveRDS(rld_wald, file.path(wald_dir, paste0("rld_", res_prefix, ".rds")))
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
dds_LRT <- DESeq(dds_filter, test = "LRT", reduced = if (batch_effect) ~ batch else ~1)
res_LRT <- results(dds_LRT)
saveRDS(res_LRT, file.path(folder,"output/LRT/", "res_LRT.rds"))

res_LRT_df <- as.data.frame(res_LRT)
res_LRT_df[[merge_key]] <- rownames(res_LRT_df)

merged_results_LRT <- merge(raw_data, res_LRT_df,
                            by.x = merge_key,
                            by.y = merge_key,
                            all.y = TRUE)

rld_LRT <- make_rld(dds_LRT)
merged_results_LRT <- add_corrected(merged_results_LRT, rld_LRT)
write.csv(merged_results_LRT, 
          file.path(folder,"output/LRT/" ,"merged_results_LRT.csv"), 
          row.names = FALSE)

if (!batch_effect) saveRDS(rld_LRT, file.path(folder,"output/LRT/", "rld_LRT.rds"))
}
