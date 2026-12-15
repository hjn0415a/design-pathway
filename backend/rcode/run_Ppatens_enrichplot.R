# backend/rcode/run_enrichplot.R
args <- commandArgs(trailingOnly = TRUE)



if (length(args) < 5) {
  stop("Usage: Rscript run_Ppatens_enrichplot.R <workspace> <method> <org_db> <pvalueCutoff> <readable>")
}

workspace  <- args[[1]]
method <- args[[2]]
org_db       <- args[[3]]
p_cut        <- as.numeric(args[[4]])


suppressPackageStartupMessages({
  library(clusterProfiler)
  library(clusterProfiler)
  library(DOSE)
  library(tidyverse)
  library(GO.db)
  library(dplyr)
})
  
#------------------------------------------------------------------
# database<-read.csv("./database/Ppatens_annotation_info.csv",header=TRUE)
# database_GO <- database[database$GO !="",]

# #추후 체크 한번 더더
# df_latest <- database_GO %>%
#   mutate(base_id = str_remove(transcriptName, "V[0-9.]+$")) %>% # 앞부분 ID 추출
#   group_by(base_id) %>%
#   slice_max(order_by = transcriptName, n = 1) %>% # 문자열 정렬상 가장 큰 값(최신) 선택
#   ungroup()




# raw_data <- data.frame(
#   gene_id = df_latest$locusName,
#   go_id = df_latest$GO)


# Pp_term2gene <- raw_data %>%
#   separate_rows(go_id, sep = " ") %>%
#   dplyr::select(go_id, gene_id)


# go_info <- AnnotationDbi::select(GO.db, 
#                                  keys = keys(GO.db), 
#                                  columns = c("ONTOLOGY", "TERM"))
# colnames(go_info) <- c("go_id", "ontology", "name")
# my_full_data <- Pp_term2gene %>%
#   inner_join(go_info, by = "go_id")

# saveRDS(my_full_data,file = "C:\\Users\\qlcsk\\Desktop\\Designpathway/Ppatens.rds")

#------------------------------------------------------------------
if (!org_db %in% c("Ppatens", "Ccamphora", "Sthermophilus_ASCC1275", "Paralichthys_olivaceus")) stop("Unsupported GO species: ", org_db)
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
database_dir <- file.path(dirname(normalizePath(script_path)), "..", "database")
my_full_data <- readRDS(file.path(database_dir, paste0(org_db, ".rds")))

run_enrich <- function(combo_names,
                       p_cut = 0.05) {
  
  for (nm in combo_names) {
    file_name    = "filtered_gene_list.csv"
    combo_dir_in <- file.path(method_path,"deg", nm)
    f <- file.path(combo_dir_in, file_name)
    
    # 파일 존재 확인
    if (!file.exists(f)) {
      cat(sprintf("⚠️ File not found: %s\n", f))
      next
    }

    # 데이터 읽기
    df <- tryCatch(
      read.csv(f, check.names = FALSE, stringsAsFactors = FALSE),
      error = function(e) {
        cat(sprintf("❌ Error reading file %s: %s\n", f, e$message))
        return(NULL)
      }    )



    
    if (is.null(df)) next


    # Entrez ID 추출 (NA 제거, 유니크)
    id_column <- if (org_db == "Paralichthys_olivaceus") "ENTREZID" else "GENE"
    ids <- df[[id_column]]
    if (!length(ids)) {
      cat(sprintf("⚠️ No valid %s IDs found in %s\n", f))
      next
    }
    
    #cat(sprintf("✓ Processing %s: %d genes with %s IDs\n", nm, length(ids)))

    # 출력 디렉토리 생성
    base_combo_dir_out <- file.path(method_path, "deg", nm)


    # GO enrichment 분석 (BP, CC, MF)
    for (ont in c("BP", "CC", "MF")) {
      cat(sprintf("  → Running GO %s enrichment...\n", ont))

      ont_dir <- file.path(base_combo_dir_out, ont)
      if (dir.exists(ont_dir)) unlink(ont_dir, recursive = TRUE)
      dir.create(ont_dir, recursive = TRUE)
      file_prefix <- paste(method, nm, "GO", ont, sep = "_")
      
      # keyType 설정: Arabidopsis의 경우 TAIR, 그 외는 ENTREZID
      bp_t2g <- my_full_data %>% filter(ontology == ont) %>% dplyr::select(go_id, gene_id)
      bp_t2n <- my_full_data %>% filter(ontology == ont) %>% dplyr::select(go_id, name)
      
      ego <- tryCatch(
        suppressMessages(
          enricher(gene=ids , minGSSize = 1, maxGSSize = 100000,TERM2GENE = bp_t2g, TERM2NAME = bp_t2n, pvalueCutoff =p_cut, qvalueCutoff = 1)

        ),
        error = function(e) {
          cat(sprintf("    ❌ Error in GO %s: %s\n", ont, e$message))
          return(NULL)
        }
      )

      # 결과가 있는 경우만 저장
      if (!is.null(ego) && !is.null(ego@result) && nrow(ego@result) > 0) {
        cat(sprintf("    ✓ Found %d significant terms\n", nrow(ego@result)))
        
        # CSV 저장
        tryCatch({
          write.csv(ego@result,
                    file.path(ont_dir, paste0(file_prefix, "_result.csv")),
                    row.names = FALSE)
        }, error = function(e) {
          cat(sprintf("    ❌ Error saving CSV: %s\n", e$message))
        })
        
        # RDS 저장
        tryCatch({
          saveRDS(ego, file.path(ont_dir, paste0(file_prefix, "_enrichResult.rds")))
        }, error = function(e) {
          cat(sprintf("    ❌ Error saving RDS: %s\n", e$message))
        })
      } else {
        cat(sprintf("    ⚠️ No significant results for GO %s\n", ont))
      }
    }
    cat(sprintf("✓ Completed: %s\n\n", nm))
  }
}


method_path <- file.path(workspace, "csv-files/output", method)
combo_csv_path <- file.path(method_path,"deg", "combo_names.csv")

if (!file.exists(combo_csv_path)) {
  stop(paste("❌ Combo CSV file not found:", combo_csv_path))
}

combo_names <- tryCatch(
  read.csv(combo_csv_path, stringsAsFactors = FALSE)[["combo"]],
  error = function(e) {
    stop(paste("❌ Error reading combo_names.csv:", e$message))
  }
)

cat(sprintf("Found %d combinations to process\n", length(combo_names)))

run_enrich(
  combo_names = combo_names,
  p_cut = p_cut
 # org_db 전달
)

