# backend/rcode/run_enrichplot.R
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 5) {
  stop("Usage: Rscript run_enrichplot.R <workspace> <method> <org_db> <pvalueCutoff> <readable> [database]")
}

workspace  <- args[[1]]
method <- args[[2]]
org_db       <- args[[3]]
p_cut        <- as.numeric(args[[4]])
SYMBOL       <- as.logical(args[[5]])
database     <- if (length(args) >= 6) args[[6]] else "GO"

if (!database %in% c("GO", "Reactome")) {
  stop(paste("Unsupported enrichment database:", database))
}

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(DOSE)

  if (database == "Reactome") {
    library(ReactomePA)
  }
  
  # Install BiocManager if not available
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
  }
  
  # Install org_db if not available
  if (!requireNamespace(org_db, quietly = TRUE)) {
    BiocManager::install(org_db)
  }
  
  library(org_db, character.only = TRUE)
})


id_map_table <- c(
  "org.At.tair.db" = "TAIR",
  "org.Hs.eg.db"   = "ENTREZID",
  "org.Mm.eg.db"   = "ENTREZID",
  "org.Ss.eg.db"   = "ENTREZID",
  "org.Rn.eg.db"   = "ENTREZID",
  "org.Dr.eg.db"   = "ENTREZID",
  "org.Gg.eg.db"   = "ENTREZID",
  "org.Ce.eg.db"   = "WORMBASE"
)
target_id_type <- id_map_table[org_db]

reactome_organism_table <- c(
  "org.Hs.eg.db" = "human",
  "org.Mm.eg.db" = "mouse"
)
reactome_organism <- unname(reactome_organism_table[org_db])

if (database == "Reactome" && is.na(reactome_organism)) {
  stop("Reactome analysis is currently available for human and mouse.")
}



run_enrich <- function(combo_names,
                       p_cut = 0.05,
                       org_db,
                       database = "GO") {
  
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

    # Entrez.ID 컬럼 확인 및 추출
    # if (!target_id_type %in% names(df) || all(is.na(df[[target_id_type]]))) {
    #   cat(sprintf("⚠️ '%s' column not found or is empty in %s. Trying to convert from the first column.\n", target_id_type, f))


    #   sym_col <- names(df)[1]

    #   # 컬럼 이름에 따라 fromType 결정
    #   from_type <- "ENSEMBL" # 기본값
    #   if (tolower(sym_col) == "ensembl") {
    #     from_type <- "ENSEMBL"
    #   } else if (tolower(sym_col) == "symbol") {
    #     from_type <- "SYMBOL"
    #   }

    #   cat(sprintf("   → Using column '%s' with fromType '%s' for EntrezID conversion.\n", sym_col, from_type))

    #   conv <- tryCatch(   
    #     # 결정된 from_type 사용
    #     bitr(df[[sym_col]], fromType = from_type, toType = target_id_type, OrgDb = get(org_db)),
    #     error = function(e) {
    #       cat(sprintf("   ❌ Error during ID conversion: %s\n", e$message))
    #       return(NULL)
    #     }
    #   )

    #   if (is.null(conv) || nrow(conv) == 0) {
    #     cat(sprintf("   ⚠️ Could not convert any symbols to Entrez IDs from column '%s'.\n", sym_col))
    #     next
    #   }

    #   # 변환된 ID를 원래 데이터프레임에 병합
    #   names(conv) <- c(sym_col, target_id_type)
    #   df <- merge(df, conv, by = sym_col, all.x = TRUE)
    #   file_prefix_entrez <- paste(method, nm, sep = "_")
    #   entrez_csv_path <- file.path(combo_dir_in, sprintf("%s_%s.csv", file_prefix_entrez, target_id_type))
    #   write.csv(df, entrez_csv_path, row.names = FALSE)
      
    #   cat(sprintf("   ✓ Successfully converted %d symbols to Entrez IDs.\n", nrow(conv)))
    # }

    # else{

    #   file_prefix_entrez <- paste(method, nm, sep = "_")
    #   entrez_csv_path <- file.path(combo_dir_in, sprintf("%s_%s.csv", file_prefix_entrez, target_id_type))
    #   write.csv(df, entrez_csv_path, row.names = FALSE)
    # }

    # Entrez ID 추출 (NA 제거, 유니크)
    ids <- unique(na.omit(df[[target_id_type]]))
    
    if (!length(ids)) {
      cat(sprintf("⚠️ No valid %s IDs found in %s\n", target_id_type, f))
      next
    }
    
    cat(sprintf("✓ Processing %s: %d genes with %s IDs\n", nm, length(ids), target_id_type))

    # 출력 디렉토리 생성
    base_combo_dir_out <- file.path(method_path, "deg", nm)


    if (database == "GO") {
      # GO enrichment 분석 (BP, CC, MF)
      for (ont in c("BP", "CC", "MF")) {
      cat(sprintf("  → Running GO %s enrichment...\n", ont))

      ont_dir <- file.path(base_combo_dir_out, ont)
      if (dir.exists(ont_dir)) unlink(ont_dir, recursive = TRUE)
      dir.create(ont_dir, recursive = TRUE)
      file_prefix <- paste(method, nm, "GO", ont, sep = "_")
      
      # keyType 설정: Arabidopsis의 경우 TAIR, 그 외는 ENTREZID

      ego <- tryCatch(
        suppressMessages(
          enrichGO(
            gene           = ids,
            OrgDb          = get(org_db),
            keyType        = target_id_type,
            ont            = ont,
            pAdjustMethod  = "BH",
            pvalueCutoff   = p_cut,
            qvalueCutoff   = 1,
            readable       = SYMBOL
        )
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
    } else {
      cat("  → Running Reactome pathway enrichment...\n")

      reactome_dir <- file.path(base_combo_dir_out, "Reactome")
      if (dir.exists(reactome_dir)) unlink(reactome_dir, recursive = TRUE)
      dir.create(reactome_dir, recursive = TRUE)
      file_prefix <- paste(method, nm, "Reactome", sep = "_")

      ego <- tryCatch(
        suppressMessages(
          ReactomePA::enrichPathway(
            gene           = as.character(ids),
            organism       = reactome_organism,
            pAdjustMethod  = "BH",
            pvalueCutoff   = p_cut,
            qvalueCutoff   = 1,
            readable       = SYMBOL
          )
        ),
        error = function(e) {
          cat(sprintf("    ❌ Error in Reactome enrichment: %s\n", e$message))
          return(NULL)
        }
      )

      if (!is.null(ego) && !is.null(ego@result) && nrow(ego@result) > 0) {
        cat(sprintf("    ✓ Found %d significant pathways\n", nrow(ego@result)))

        tryCatch({
          write.csv(
            ego@result,
            file.path(reactome_dir, paste0(file_prefix, "_result.csv")),
            row.names = FALSE
          )
        }, error = function(e) {
          cat(sprintf("    ❌ Error saving Reactome CSV: %s\n", e$message))
        })

        tryCatch({
          saveRDS(
            ego,
            file.path(reactome_dir, paste0(file_prefix, "_enrichResult.rds"))
          )
        }, error = function(e) {
          cat(sprintf("    ❌ Error saving Reactome RDS: %s\n", e$message))
        })
      } else {
        cat("    ⚠️ No significant Reactome pathways\n")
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
  p_cut = p_cut,
  org_db = org_db,
  database = database
)

cat("\n✅ All enrichment analyses completed!\n")
# run_enrich_genedi_min <- function(result_root,
#                                   output_root,
#                                   combo_names,
#                                   file_name    = "filtered_gene_list.csv",
#                                   showCategory = 10,
#                                   p_cut        = 0.05,
#                                   save_ego     = TRUE,
#                                   width        = 8,
#                                   height       = 6,
#                                   org_db       = "org.Hs.eg.db") {  # org_db 추가

#   for (nm in combo_names) {
#     combo_dir_in <- file.path(result_root, nm)
#     f <- file.path(combo_dir_in, file_name)
    
#     # 파일 존재 확인
#     if (!file.exists(f)) {
#       cat(sprintf("⚠️ File not found: %s\n", f))
#       next
#     }

#     # 데이터 읽기
#     df <- tryCatch(
#       read.csv(f, check.names = FALSE, stringsAsFactors = FALSE),
#       error = function(e) {
#         cat(sprintf("❌ Error reading file %s: %s\n", f, e$message))
#         return(NULL)
#       }
#     )
    
#     if (is.null(df)) next

#     # Entrez.ID 컬럼 확인 및 추출
#     if (!"Entrez.ID" %in% names(df) || all(is.na(df$Entrez.ID))) {
#       cat(sprintf("⚠️ 'Entrez.ID' column not found or is empty in %s. Trying to convert from the first column.\n", f))


#       sym_col <- names(df)[1]

#       # 컬럼 이름에 따라 fromType 결정
#       from_type <- "SYMBOL" # 기본값
#       if (tolower(sym_col) == "gene_id") {
#         from_type <- "ENSEMBL"
#       } else if (tolower(sym_col) == "gene_name") {
#         from_type <- "SYMBOL"
#       }

#       cat(sprintf("   → Using column '%s' with fromType '%s' for EntrezID conversion.\n", sym_col, from_type))

#       conv <- tryCatch(
#         # 결정된 from_type 사용
#         bitr(df[[sym_col]], fromType = from_type, toType = "ENTREZID", OrgDb = get(org_db)),
#         error = function(e) {
#           cat(sprintf("   ❌ Error during ID conversion: %s\n", e$message))
#           return(NULL)
#         }
#       )

#       if (is.null(conv) || nrow(conv) == 0) {
#         cat(sprintf("   ⚠️ Could not convert any symbols to Entrez IDs from column '%s'.\n", sym_col))
#         next
#       }

#       # 변환된 ID를 원래 데이터프레임에 병합
#       names(conv) <- c(sym_col, "Entrez.ID")
#       df <- merge(df, conv, by = sym_col, all.x = TRUE)
      
#       cat(sprintf("   ✓ Successfully converted %d symbols to Entrez IDs.\n", nrow(conv)))
#     }

#     # Entrez ID 추출 (NA 제거, 유니크)
#     ids <- unique(na.omit(df$Entrez.ID))
    
#     if (!length(ids)) {
#       cat(sprintf("⚠️ No valid Entrez IDs found in %s\n", f))
#       next
#     }
    
#     cat(sprintf("✓ Processing %s: %d genes with Entrez IDs\n", nm, length(ids)))

#     # 출력 디렉토리 생성
#     combo_dir_out <- file.path(output_root, nm)
#     fig_dir <- file.path(combo_dir_out, "figure")
#     if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

#     # GO enrichment 분석 (BP, CC, MF)
#     for (ont in c("BP", "CC", "MF")) {
#       cat(sprintf("  → Running GO %s enrichment...\n", ont))
      
#       ego <- tryCatch(
#         suppressMessages(
#           enrichGO(
#             gene           = ids,
#             OrgDb          = get(org_db),
#             keyType        = "ENTREZID",
#             ont            = ont,
#             pAdjustMethod  = "BH",
#             pvalueCutoff   = p_cut,
#             qvalueCutoff   = 1,
#             readable       = TRUE
#           )
#         ),
#         error = function(e) {
#           cat(sprintf("    ❌ Error in GO %s: %s\n", ont, e$message))
#           return(NULL)
#         }
#       )

#       # 결과가 있는 경우만 저장
#       if (!is.null(ego) && !is.null(ego@result) && nrow(ego@result) > 0) {
#         cat(sprintf("    ✓ Found %d significant terms\n", nrow(ego@result)))
        
#         # CSV 저장
#         tryCatch({
#           write.csv(ego@result,
#                     file.path(combo_dir_out, sprintf("GO_%s_result.csv", ont)),
#                     row.names = FALSE)
#         }, error = function(e) {
#           cat(sprintf("    ❌ Error saving CSV: %s\n", e$message))
#         })
        
#         # 플롯 생성 및 저장
#         tryCatch({
#           p <- dotplot(ego, showCategory = showCategory,
#                        x = "GeneRatio", color = "p.adjust") +
#                ggtitle(sprintf("GO %s - %s", ont, nm))
          
#           ggsave(file.path(fig_dir, sprintf("GO_%s.svg", ont)),
#                  p, width = width, height = height)
#         }, error = function(e) {
#           cat(sprintf("    ❌ Error creating plot: %s\n", e$message))
#         })
        
#         # RDS 저장 (옵션)
#         if (isTRUE(save_ego)) {
#           tryCatch({
#             saveRDS(ego, file.path(combo_dir_out, sprintf("GO_%s_ego.rds", ont)))
#           }, error = function(e) {
#             cat(sprintf("    ❌ Error saving RDS: %s\n", e$message))
#           })
#         }
#       } else {
#         cat(sprintf("    ⚠️ No significant results for GO %s\n", ont))
#       }
#     }
#     cat(sprintf("✓ Completed: %s\n\n", nm))
#   }
# }

# # 메인 실행 부분
# combo_csv_path <- file.path(result_root, "combo_names.csv")

# if (!file.exists(combo_csv_path)) {
#   stop(paste("❌ Combo CSV file not found:", combo_csv_path))
# }

# combo_names <- tryCatch(
#   read.csv(combo_csv_path, stringsAsFactors = FALSE)[["combo"]],
#   error = function(e) {
#     stop(paste("❌ Error reading combo_names.csv:", e$message))
#   }
# )

# cat(sprintf("Found %d combinations to process\n", length(combo_names)))

# run_enrich_genedi_min(
#   result_root = result_root,
#   output_root = output_root,
#   combo_names = combo_names,
#   showCategory = showCategory,
#   p_cut = p_cut,
#   width = width,
#   height = height,
#   org_db = org_db  # org_db 전달
# )

# cat("\n✅ All enrichment analyses completed!\n")
