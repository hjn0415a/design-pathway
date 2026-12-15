# 경로 설정
input_file <- "~/Documents/Codex/2026-12-05/new-chat-2/outputs/ASCC1275_GO_TERM2GENE.tsv"
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (!length(script_arg)) stop("Run this script with Rscript.")
script_path <- sub("^--file=", "", script_arg[[1]])
db_dir <- file.path(dirname(normalizePath(script_path)), "..", "database", "Gene Ontology")
output <- file.path(dirname(db_dir), "Sthermophilus_ASCC1275")

# TSV의 GO_ID를 기존 분석용 go_id 열 이름으로 맞춥니다.
genes <- read.delim(input_file, fileEncoding = "UTF-8-BOM", colClasses = "character")
names(genes)[names(genes) == "GO_ID"] <- "go_id"
go <- read.csv(file.path(db_dir, "GO_information.csv"), fileEncoding = "UTF-8-BOM")
obsolete <- read.csv(file.path(db_dir, "GO_obsolete.csv"), fileEncoding = "UTF-8-BOM")
genes <- unique(genes[c("gene_id", "go_id")])

# 공식 대체 ID가 현재 GO 목록에 있을 때만 치환 (consider는 제외)
replacement <- obsolete$replaced_by[match(genes$go_id, obsolete$id)]
change <- !genes$go_id %in% go$id & replacement %in% go$id
replaced <- data.frame(gene_id = genes$gene_id[change],
                       old_go_id = genes$go_id[change], new_go_id = replacement[change])
genes$go_id[change] <- replacement[change]
genes <- unique(genes)

# GO 분류와 이름 연결
index <- match(genes$go_id, go$id)
genes$ontology <- go$ontology[index]
genes$name <- go$name[index]
matched <- !is.na(index)
result <- genes[matched, c("go_id", "gene_id", "ontology", "name")]
rownames(result) <- NULL

# 결과 저장
saveRDS(result, paste0(output, ".rds"))
write.csv(replaced, paste0(output, "_replaced_go.csv"), row.names = FALSE)
write.csv(genes[!matched, c("gene_id", "go_id")],
          paste0(output, "_unmatched_go.csv"), row.names = FALSE)
cat("저장:", nrow(result), "행 / 치환:", nrow(replaced), "행 / 미매칭:", sum(!matched), "행\n")
