library(limma)


working_directory <-"W:\\Collaborative Drive\\분석\\조성보 교수님\\공공 데이터\\GSE43826"
setwd(working_directory)
# 2. 데이터 불러오기 (이미지 구조 반영) [cite: 83]
# 첫 두 행이 헤더 정보이므로 별도 처리가 필요합니다.
raw_data <- read.csv(file.path(working_directory,"array_matrix_file_day98_NK_NR.csv"), stringsAsFactors = FALSE)


group_row <- unlist(raw_data[1, ])
valid_col_indices <- which(!is.na(group_row) & group_row != "")

# 1. 데이터 로드 (image_584a73.png 데이터)
# df: ID_REF와 6개의 샘플 컬럼이 있는 데이터프레임
data_matrix <- as.matrix(raw_data[2:nrow(raw_data), valid_col_indices]) 
rownames(data_matrix) <- raw_data[2:nrow(raw_data),1]
data_numeric <- apply(data_matrix, 2, as.numeric)
rownames(data_numeric) <- rownames(data_matrix)
# 2. Log2 변환 (정석 단계)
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