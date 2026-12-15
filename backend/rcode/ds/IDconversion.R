args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 4) {
  stop(paste0("Expected 4 arguments, got ", length(args), ". Usage: Rscript IDconversion.R <csv_path> <species> <from_type> <to_types>"))
}

# 1. 유저 파라미터 (예시)
csv_path        <- args[1]       # 변환할 CSV 파일 경로
user_species_pkg <- args[2] # 유저가 선택한 패키지명
from_type        <- args[3]       # 파일 내 입력 ID 열 이름
to_types         <- unlist(strsplit(args[4], ",")) # 변환하고 싶은 타입들

# 2. 패키지 자동 설치 및 로드
# 패키지가 설치되어 있지 않으면 설치하고, 있으면 바로 로드합니다.

library(user_species_pkg, character.only = TRUE)

# 3. 문자열로부터 실제 DB 객체 할당
# library()를 하면 패키지 이름과 동일한 객체가 메모리에 올라옵니다.
current_db <- get(user_species_pkg)

# 4. 데이터 로드 (전체 데이터를 텍스트로 읽음)
# header=FALSE로 읽어야 2행(control/case)이 데이터로 처리되어 슬라이싱이 쉬워집니다.
df_full <- read.csv(csv_path, header = FALSE, stringsAsFactors = FALSE)

# 5. 변환 대상 설정 (3행부터 끝까지)
# clean_keys를 만들 때 3행의 특정 열만 참조합니다.
target_col_idx <- which(df_full[1, ] == from_type) # from_type 열 번호 찾기

# 데이터가 시작되는 3행부터의 ID들만 추출
raw_ids <- df_full[3:nrow(df_full), target_col_idx]

# ENSEMBL 버전 제거 전처리
clean_keys <- if (from_type == "ENSEMBL") gsub("\\..*", "", raw_ids) else raw_ids

# 6. 반복문을 통한 다중 변환
for (target in to_types) {
  if (target %in% columns(current_db)) {
    # 3행 이후 데이터에 대해서만 변환 실행
    converted_values <- mapIds(current_db,
                               keys = clean_keys,
                               column = target,
                               keytype = from_type,
                               multiVals = "first")
    
    # 결과 열 생성 (1행은 이름, 2행은 비우고, 3행부터 결과 채우기)
    new_col <- c(target, "", as.character(converted_values))
    
    # 기존 데이터프레임에 옆으로 붙이기
    df_full <- cbind(df_full, new_col)
  }
}

# 7. 저장 (행/열 이름 없이 데이터 통째로 저장)
write.table(df_full, csv_path, sep = ",", row.names = FALSE, col.names = FALSE, na = "")
cat(paste0("성공: 결과가 '", csv_path, "'에 저장되었습니다.\n"))
