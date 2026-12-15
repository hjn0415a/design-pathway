
library(limma)


working_directory <-"C:\\Users\\qlcsk\\Desktop\\Designpathway\\design-pathway/frontend\\data"
control_group <- "N"
log_transform <- "True"
setwd(working_directory)
# 2. 데이터 불러오기 (이미지 구조 반영) [cite: 83]
# 첫 두 행이 헤더 정보이므로 별도 처리가 필요합니다.


folder <- working_directory


raw_data <- read.csv(file.path(working_directory,"limma_test.csv"), stringsAsFactors = FALSE)
merge_key <- names(raw_data)[1]

dir.create(file.path(folder, "output"), showWarnings = FALSE)
dir.create(file.path(folder, "output/LRT"), recursive = TRUE, showWarnings = FALSE)

valid_cols <- which(!is.na(raw_data[1, ]) & raw_data[1, ] != "")
analysis_data <- raw_data[-1, valid_cols]  # 2번째 행부터, Gene.Symbol 제외
data_numeric <- as.data.frame(lapply(analysis_data, as.numeric))
rownames(data_numeric) <- raw_data[-1, 1]

if (log_transform == "True"){ 
  log2_data <- log2(data_numeric)
} else {
  log2_data <- data_numeric
}


group <- as.character(unlist(raw_data[1, valid_cols], use.names = FALSE))
group_names <- unique(group)
# limma_test.csv → group_names: "N" "U"
num_groups <- length(group_names)

case_groups <- setdiff(group_names, control_group)
wald_folder_names <- c()

if (num_groups ==2){
  res_prefix <- paste0("limma_", case_groups, "_", control_group)
  limma_dir <- file.path(folder, "output", res_prefix)
  dir.create(limma_dir, recursive = TRUE, showWarnings = FALSE)
  wald_folder_names <- c(wald_folder_names, res_prefix)

  group_design <- factor(group, levels = c(control_group, case_groups))
  design <- model.matrix(~ group_design)
  fit <- lmFit(log2_data, design)
  fit <- eBayes(fit, trend = TRUE)
  # 전체 유전자, 정렬 없음
  results <- topTable(fit, coef = 2, number = Inf, sort.by = "none", adjust.method = "BH")
  results_df <- as.data.frame(results)
  results_df[[merge_key]] <- rownames(results_df)
  colnames(results_df)[colnames(results_df) == "logFC"] <- "log2FoldChange"
  colnames(results_df)[colnames(results_df) == "adj.P.Val"] <- "padj"
  colnames(results_df)[colnames(results_df) == "t"] <- "stat"
  matched_log2 <- as.data.frame(log2_data[rownames(results), , drop = FALSE])
  colnames(matched_log2) <- paste0("log2_", colnames(matched_log2))
  results_df <- cbind(results_df, matched_log2)
  merged_results <- merge(raw_data, results_df,
                          by.x = merge_key, by.y = merge_key,all.x = TRUE,
                          all.y = TRUE)
  write.csv(merged_results,
            file.path(limma_dir, paste0("merged_results_", res_prefix, ".csv")),
            row.names = FALSE)
            
            
            }
        

  








  group <- factor(c(rep("control", 3), rep("case", 3)))
design <- model.matrix(~0 + group)
colnames(design) <- c("control", "case")

# 4. limma 분석 (표준 워크플로우)
# 선형 모델 적합
fit <- lmFit(log2_data, design)

# 비교 설정 (Case - Control)
contrast.matrix <- makeContrasts(case - control, levels = design)
fit2 <- contrasts.fit(fit, contrast.matrix)

# 5. Empirical Bayes 보정 (가장 중요한 통계 단계)
# trend=FALSE (마이크로어레이/정규화 완료 데이터용 표준 설정)
fit2 <- eBayes(fit2)

# 6. 최종 결과 추출 (DEG 리스트)
# adj.P.Val: FDR (보정된 p-value)
results <- topTable(fit2, coef = 1, adjust = "BH", number = Inf)
  
  
}






















# 수치가 크기 때문에(10,000대) 통계적 선형성을 위해 로그 변환이 필수입니다.
# 이미 최솟값이 2.438로 보정되어 있으므로 +1 없이 바로 처리해도 무방합니다.
log2_data <- log2(data_numeric)

# 3. 실험 설계 (Design Matrix)
# Control 3개 vs Case 3개
group <- factor(c(rep("control", 3), rep("case", 3)))
design <- model.matrix(~0 + group)
colnames(design) <- c("control", "case")

# 4. limma 분석 (표준 워크플로우)
# 선형 모델 적합
fit <- lmFit(log2_data, design)

# 비교 설정 (Case - Control)
contrast.matrix <- makeContrasts(case - control, levels = design)
fit2 <- contrasts.fit(fit, contrast.matrix)

# 5. Empirical Bayes 보정 (가장 중요한 통계 단계)
# trend=FALSE (마이크로어레이/정규화 완료 데이터용 표준 설정)
fit2 <- eBayes(fit2)

# 6. 최종 결과 추출 (DEG 리스트)
# adj.P.Val: FDR (보정된 p-value)
results <- topTable(fit2, coef = 1, adjust = "BH", number = Inf)

# 7. 필터링 및 확인
# 보통 절댓값 Log2FC > 1 (2배 차이) & adj.P.Val < 0.05 기준
degs <- results[results$adj.P.Val < 0.05 & abs(results$logFC) >= 1, ]

# CSV 저장 (시각화 사이트 업로드용)
write.csv(results, "final_deg_results.csv")