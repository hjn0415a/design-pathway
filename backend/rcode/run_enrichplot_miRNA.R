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
args <- commandArgs(trailingOnly = TRUE)

workspace <- args[1]
method <- args[2]
combo_select <- args[3]

# 선택:
# "validated_only"
# "predicted_only"
# "validated_predicted"
# "validated_first_missing_predicted"
search_strategy <- args[4]

# GO enrichment option
showCategory <- as.integer(args[5])
org_db <- args[6]
p_cut <- as.numeric(args[7])
width <- as.numeric(args[8])
height <- as.numeric(args[9])

# 추가 옵션
# "target"  : target/miRNA_target_*.csv 기반 분석
# "network" : target/miRNA_target_*_share_{threshold}.csv 기반 분석
source_mode <- ifelse(length(args) >= 10, args[10], "target")

# network mode에서 사용할 share threshold
# 예: 2이면 miRNA_target_validated_only_share_2.csv 읽음
share_threshold <- ifelse(
  length(args) >= 11 && args[11] != "",
  as.integer(args[11]),
  2
)

key_type <- "ENTREZID"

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

get_strategy_folder_name <- function(search_strategy) {

  strategy_name <- search_strategy

  if (strategy_name == "validated_only") {
    strategy_name <- "validated"
  } else if (strategy_name == "predicted_only") {
    strategy_name <- "predicted"
  }

  strategy_name
}

get_input_and_output_path <- function(target_dir,search_strategy,source_mode,share_threshold) {

  strategy_folder <- get_strategy_folder_name(search_strategy)

  if (source_mode == "network") {

    input_file <- file.path(
      target_dir,paste0("miRNA_target_",search_strategy,"_share_",share_threshold,".csv")
    )

    output_root <- file.path(
      target_dir,paste0(strategy_folder,"_share_",share_threshold)
    )

    input_label <- paste0("share_", share_threshold)

  } else {

    input_file <- file.path(
      target_dir,paste0("miRNA_target_",search_strategy,".csv")
    )

    output_root <- file.path(target_dir,strategy_folder)

    input_label <- "target"
  }

  list(
    input_file = input_file,
    output_root = output_root,
    input_label = input_label,
    strategy_folder = strategy_folder
  )
}

get_entrez_ids <- function(df) {

  colnames(df) <- trimws(colnames(df))

  ids <- character()

  if ("ENTREZID" %in% colnames(df)) {

    ids <- as.character(df$ENTREZID)
    ids <- unlist(strsplit(ids, "[;, ]+"))
    ids <- unique(na.omit(ids))
    ids <- ids[ids != ""]
    ids <- ids[!is.na(ids)]
  }

  if (length(ids) == 0 && "SYMBOL" %in% colnames(df)) {

    symbols <- unique(na.omit(as.character(df$SYMBOL)))
    symbols <- symbols[symbols != ""]
    symbols <- symbols[!is.na(symbols)]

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
        ids <- ids[!is.na(ids)]
      }
    }
  }

  if (length(ids) == 0) {stop("유효한 ENTREZID 또는 SYMBOL을 찾지 못했습니다.")
  }

  ids
}

save_go_result <- function(ego, ont) {

  ont_dir <- file.path(output_root,ont)

  make_dir(ont_dir)

  file_prefix <- paste0("GO_", ont)

  if (is.null(ego) || is.null(ego@result) || nrow(ego@result) == 0) {

    write.csv(data.frame(message = paste0("No significant GO ", ont, " result")),
      file.path(ont_dir,paste0(file_prefix, "_no_result.csv")),
      row.names = FALSE
    )

    return(NULL)
  }

  write.csv(ego@result,file.path(ont_dir,paste0(file_prefix, "_result.csv")),
    row.names = FALSE
  )

  p <- enrichplot::dotplot(ego,showCategory = showCategory,x = "GeneRatio",color = "p.adjust"
  ) +
    ggplot2::ggtitle(
      paste(combo_select,search_strategy,input_label,paste0("GO_", ont))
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

  saveRDS(
    ego,
    file.path(
      ont_dir,
      paste0(file_prefix, "_enrichResult.rds")
    )
  )
}

run_go_enrichment <- function(ids) {

  for (ont in c("BP", "CC", "MF")) {

    ego <- tryCatch(
      suppressMessages(
        clusterProfiler::enrichGO(
          gene = ids,
          OrgDb = org_db,
          keyType = key_type,
          ont = ont,
          pAdjustMethod = "BH",
          pvalueCutoff = p_cut,
          qvalueCutoff = 1,
          readable = TRUE
        )
      ),
      error = function(e) NULL
    )

    save_go_result(ego, ont)
  }
}

# =========================
# Path
# =========================

base_dir <- file.path(
  workspace,
  "csv-files/output",
  method,
  "deg-miRNA",
  combo_select
)

target_dir <- file.path(
  base_dir,
  "target"
)

if (!dir.exists(target_dir)) {
  stop("target 폴더를 찾지 못했습니다: ", target_dir)
}

path_info <- get_input_and_output_path(
  target_dir = target_dir,
  search_strategy = search_strategy,
  source_mode = source_mode,
  share_threshold = share_threshold
)

input_file <- path_info$input_file
output_root <- path_info$output_root
input_label <- path_info$input_label
strategy_folder <- path_info$strategy_folder

if (!file.exists(input_file)) {
  stop("GO enrichment 입력 파일을 찾지 못했습니다: ", input_file)
}

make_dir(output_root)

file_prefix_base <- paste(
  method,
  combo_select,
  search_strategy,
  input_label,
  sep = "_"
)

# =========================
# Run
# =========================

target_df <- read.csv(
  input_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

ids <- get_entrez_ids(target_df)

write.csv(
  data.frame(ENTREZID = ids),
  file.path(
    output_root,
    "target_ENTREZID_list.csv"
  ),
  row.names = FALSE
)

run_go_enrichment(ids)

message("GO enrichment 완료")
message("Input file: ", input_file)
message("Output root: ", output_root)
