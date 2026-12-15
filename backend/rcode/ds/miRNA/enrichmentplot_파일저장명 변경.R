suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
  library(ggplot2)
  library(dplyr)
  library(stringr)
  library(org.Hs.eg.db)
})

options(scipen = 999)

# =========================
# User setting
# =========================

workspace <- "C:/Users/dspark/design-pathway/backend/users/e2d5b0f0-691c-11f1-b52e-0242ac120003"
method <- "wald_case_control"

# 선택: "Statistical" 또는 "TopN"
filter_mode <- "TopN"

# Statistical 예시:
# "FC1.5_p0.05", "FC1.5_p0.01", "FC2_p0.05", "FC2_p0.01"
# TopN 예시:
# "Top50_padj", "Top100_padj", "Top200_padj"
combo_select <- "Top200_padj"

# 선택:
# "validated_only"
# "predicted_only"
# "validated_predicted"
# "validated_first_missing_predicted"
search_strategy <- "validated_first_missing_predicted"

# GO enrichment option
showCategory <- 10
p_cut <- 0.05
width <- 8
height <- 6

org_db <- org.Hs.eg.db
key_type <- "ENTREZID"

# =========================
# Path
# =========================

target_dir <- file.path(
  workspace,
  "csv-files/output",
  method,
  "miRNA_deg",
  filter_mode,
  combo_select,
  "target"
)

target_file <- file.path(
  target_dir,
  paste0("miRNA_target_", search_strategy, ".csv")
)

output_root <- file.path(
  target_dir,
  "enrich",
  search_strategy
)

if (!file.exists(target_file)) {
  stop("miRNA_target 파일을 찾지 못했습니다: ", target_file)
}

dir.create(
  output_root,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!dir.exists(output_root)) {
  stop("output_root 폴더 생성 실패: ", output_root)
}

file_prefix_base <- paste(
  method,
  combo_select,
  search_strategy,
  sep = "_"
)

# =========================
# Functions
# =========================

make_dir <- function(path) {
  dir.create(
    path,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  if (!dir.exists(path)) {
    stop("폴더 생성 실패: ", path)
  }
}

get_entrez_ids <- function(df) {
  
  colnames(df) <- trimws(colnames(df))
  
  ids <- character()
  
  if ("ENTREZID" %in% colnames(df)) {
    
    ids <- as.character(df$ENTREZID)
    ids <- unlist(strsplit(ids, "[;, ]+"))
    ids <- unique(na.omit(ids))
    ids <- ids[ids != ""]
  }
  
  if (length(ids) == 0 && "SYMBOL" %in% colnames(df)) {
    
    symbols <- unique(na.omit(as.character(df$SYMBOL)))
    symbols <- symbols[symbols != ""]
    
    if (length(symbols) > 0) {
      
      conv <- tryCatch(
        clusterProfiler::bitr(
          symbols,
          fromType = "SYMBOL",
          toType = "ENTREZID",
          OrgDb = org_db
        ),
        error = function(e) NULL
      )
      
      if (!is.null(conv) && nrow(conv) > 0) {
        ids <- unique(na.omit(as.character(conv$ENTREZID)))
        ids <- ids[ids != ""]
      }
    }
  }
  
  if (length(ids) == 0) {
    stop("유효한 ENTREZID 또는 SYMBOL을 찾지 못했습니다.")
  }
  
  ids
}

save_go_result <- function(ego, ont) {
  
  ont_dir <- file.path(
    output_root,
    ont
  )
  
  make_dir(ont_dir)
  
  file_prefix <- paste0("GO_",ont)
  
  if (is.null(ego) || is.null(ego@result) || nrow(ego@result) == 0) {
    
    write.csv(
      data.frame(
        message = paste0("No significant GO ", ont, " result")
      ),
      file.path(
        ont_dir,
        paste0(file_prefix, "_no_result.csv")
      ),
      row.names = FALSE
    )
    
    return(NULL)
  }
  
  # result 저장
  write.csv(
    ego@result,
    file.path(
      ont_dir,
      paste0(file_prefix, "_result.csv")
    ),
    row.names = FALSE
  )
  
  # dotplot 저장
  p <- enrichplot::dotplot(
    ego,
    showCategory = showCategory,
    x = "GeneRatio",
    color = "p.adjust"
  ) +
    ggplot2::ggtitle(
      paste(combo_select, search_strategy, paste0("GO_", ont))
    )
  
  ggplot2::ggsave(
    filename = file.path(
      ont_dir,
      paste0(file_prefix, "_dotplot.svg")
    ),
    plot = p,
    width = width,
    height = height
  )
  
  # RDS 저장
  saveRDS(
    ego,
    file.path(
      ont_dir,
      paste0(file_prefix, "_enrichResult.rds")
    )
  )
}

# =========================
# Run
# =========================

target_df <- read.csv(
  target_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

ids <- get_entrez_ids(target_df)

write.csv(
  data.frame(ENTREZID = ids),
  file.path(output_root, "target_ENTREZID_list.csv"),
  row.names = FALSE
)

run_go_enrichment(ids)

message("Enrichment plot 완료")