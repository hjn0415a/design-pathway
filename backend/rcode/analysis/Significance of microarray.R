

# 3. samr 다시 로드
library(samr)

working_directory <-"W:\\Collaborative Drive\\분석\\조아진 교수님\\GSE104954\\Result\\FSGS_FSGSMCD_MCD_30/MCD FSGSMCD"
setwd(working_directory)
# 2. 데이터 불러오기 (이미지 구조 반영) [cite: 83]
# 첫 두 행이 헤더 정보이므로 별도 처리가 필요합니다.
raw_data <- read.csv(file.path(working_directory,"designpathway_input_MCD FSGSMCD.csv"), header = FALSE, stringsAsFactors = FALSE)

# 데이터 영역 추출 (3행부터 실제 발현값, 2열부터 샘플 데이터) [cite: 19]
expression_matrix <- as.matrix(raw_data[3:nrow(raw_data), 2:ncol(raw_data)])
expression_matrix <- apply(expression_matrix, 2, as.numeric) # 숫자형 변환

# 유전자 ID 추출 (첫 번째 열)
gene_ids <- raw_data[3:nrow(raw_data), 1]

# 3. 그룹 라벨 설정 (FSGS = 1, MCD = 2) [cite: 20, 84]
group_labels <- as.character(raw_data[2, 2:ncol(raw_data)])

cat("유니크값:", unique(group_labels), "\n")

y <- ifelse(group_labels == "MCD", 1, 
            ifelse(group_labels == "FSGSMCD", 2, NA))

# FSGS와 MCD 그룹에 해당하는 샘플만 필터링 (결측치 제외) 
valid_samples <- which(!is.na(y))
x_final <- expression_matrix[, valid_samples]
y_final <- y[valid_samples]

#a 4. SAM 데이터 객체 생성 [cite: 19]


data_list <- list(
  x = x_final, 
  y = y_final, 
  geneid = as.character(gene_ids), 
  genenames = as.character(gene_ids), 
  logged2 = TRUE
)

# 2. samr 실행 (인자 이름을 생략하거나 'data'라고 명시)
# 주의: x=x_final 처럼 낱개로 넣으면 안 됩니다.
samr_obj <- samr(data = data_list, resp.type = "Two class unpaired", nperms = 100)

delta <-0.5

png("SAM_Plot_Result.png", width = 800, height = 800)
samr.plot(samr_obj, del = delta)
dev.off()

delta_table_obj <- samr.compute.delta.table(samr_obj)



######################signficant################################
sig_genes <- samr.compute.siggenes.table(
  samr.obj = samr_obj, 
  del = delta, 
  data = data_list, 
  delta.table = delta_table_obj,  # 이 부분이 추가되어야 오류가 해결됩니다!
  all.genes = FALSE
)
sig_genes_all <- rbind(sig_genes$genes.up, sig_genes$genes.lo)

# 작업 디렉토리에 'Significant_Genes_Results.csv' 파일이 생성됩니다.
write.csv(sig_genes_all, "Significant_Genes_Results.csv", row.names = FALSE)

cat("분석 결과 파일들이 다음 경로에 저장되었습니다:\n", getwd())


######################all###############################
sig_genes_all_raw <- samr.compute.siggenes.table(
  samr.obj = samr_obj, 
  del = delta, 
  data = data_list, 
  delta.table = delta_table_obj, 
  all.genes = TRUE  # 이 부분이 핵심입니다!
)

# 2. 상향/하향 전체 리스트 합치기
# all.genes = TRUE일 경우 genes.up과 genes.lo에 전체 데이터가 나누어 담깁니다.
all_genes_table <- rbind(sig_genes_all_raw$genes.up, sig_genes_all_raw$genes.lo)

# 3. CSV로 저장
write.csv(all_genes_table, "SAM_All_Genes_Full_List.csv", row.names = FALSE)




print(sig_genes)