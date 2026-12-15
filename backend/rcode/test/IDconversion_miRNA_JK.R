suppressPackageStartupMessages({
  library(multiMiR)
  library(dplyr)
  library(readr)
  library(stringr)
  library(tibble)
})

options(scipen = 999)

# =========================
# User setting
# =========================
#args <- commandArgs(trailingOnly = TRUE)

workspace <- "C:\\Users\\qlcsk\\Desktop\\Designpathway\\design-pathway/backend\\users\\c4714ee4-8a23-11f1-bb35-0242ac120003"
method <- "wald_case_control"

# 선택: "Statistical" 또는 "TopN"
filter_type <- "Statistical"

predicted_cutoff <-20
evidence_filter <- "all"
search_strategy_select <- "predicted_only"

# 선택:
# "validated_only"
# "predicted_only"
# "validated_predicted"
# "validated_first_missing_predicted"
# "all"

# =========================
# Path
# =========================
predicted_cutoff_type <- "p"
min_db_support <- 1

all_search_strategies <- c(
  "validated_only",
  "predicted_only",
  "validated_predicted",
  "validated_first_missing_predicted"
)

if (search_strategy_select == "all") {
  
  search_strategies <- all_search_strategies
  
} else if (search_strategy_select %in% all_search_strategies) {
  
  search_strategies <- search_strategy_select
  
} else {
  
  stop(
    "search_strategy_select 값이 올바르지 않습니다: ", search_strategy_select, "\n",
    "사용 가능 값: ",
    paste(c(all_search_strategies, "all"), collapse = ", ")
  )
}

species <- "hsa"

input_root <- file.path(
  workspace,
  "csv-files/output",
  method,
  "deg-miRNA",
  filter_type
)

if (!dir.exists(input_root)) {
  stop("input_root 폴더가 없습니다: ", input_root)
}

combo_csv <- file.path(input_root, "combo_names.csv")

if (file.exists(combo_csv)) {
  
  combo_df <- read.csv(
    combo_csv,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  if ("combo" %in% colnames(combo_df)) {
    combo_names <- combo_df$combo
  } else {
    combo_names <- combo_df[[1]]
  }
  
  input_files <- file.path(
    input_root,
    combo_names,
    "filtered_miRNA_list.csv"
  )
  
} else {
  
  input_files <- list.files(
    input_root,
    pattern = "^filtered_miRNA_list\\.csv$",
    recursive = TRUE,
    full.names = TRUE
  )
}

input_files <- input_files[file.exists(input_files)]

if (length(input_files) == 0) {
  stop(
    "분석할 filtered_miRNA_list.csv 파일을 찾지 못했습니다.\n",
    "input_root: ", input_root
  )
}

# =========================
# Functions
# =========================

update_strategy_names <- function(target_root, strategy_nm, target_file_path = NULL) {
  
  if (!dir.exists(target_root)) {dir.create(target_root,recursive = TRUE,showWarnings = FALSE
    )
  }
  
  if (!dir.exists(target_root)) {stop("target 폴더 생성 실패: ", target_root)
  }
  
  strategy_csv <- file.path(target_root, "search_strategy_names.csv")
  
  if (dir.exists(strategy_csv)) {stop("search_strategy_names.csv 경로가 파일이 아니라 폴더입니다: ", strategy_csv)
  }
  
  target_nm <- tools::file_path_sans_ext(basename(target_file_path))
  
  new_row <- tibble::tibble(target_name = target_nm)
  
  empty_df <- tibble::tibble(target_name = character())
  
  if (file.exists(strategy_csv)) {
    
    old_df <- tryCatch(
      readr::read_csv(
        strategy_csv,
        show_col_types = FALSE
      ),
      error = function(e) empty_df
    )
    
  } else {old_df <- empty_df}
  
  if ("target_name" %in% colnames(old_df)) {
    
    old_df <- old_df %>%
      dplyr::select(target_name)
    
  } else if ("target_file" %in% colnames(old_df)) {
    
    old_df <- old_df %>%
      dplyr::mutate(
        target_name = tools::file_path_sans_ext(
          basename(.data$target_file)
        )
      ) %>%
      dplyr::select(target_name)
    
  } else {
    
    old_df <- empty_df
  }
  
  strategy_df <- old_df %>%
    dplyr::filter(.data$target_name != .env$target_nm) %>%
    dplyr::bind_rows(new_row) %>%
    dplyr::distinct(.data$target_name, .keep_all = TRUE) %>%
    dplyr::mutate(
      strategy = sub("^miRNA_target_", "", .data$target_name),
      strategy_order = match(.data$strategy, all_search_strategies)
    ) %>%
    dplyr::arrange(.data$strategy_order) %>%
    dplyr::select(target_name)
  
  readr::write_csv(
    strategy_df,
    strategy_csv
  )
}

norm_mirna <- function(x) {
  x %>%
    as.character() %>%
    stringr::str_trim() %>%
    stringr::str_replace_all("[_ ]+", "-") %>%
    stringr::str_replace(
      stringr::regex(paste0("^", species, "-mir"), ignore_case = TRUE),
      paste0(species, "-miR")
    )
}

paste_unique <- function(x) {
  x <- unique(na.omit(as.character(x)))
  x <- x[x != ""]
  
  ifelse(
    length(x) == 0,
    NA_character_,
    paste(x, collapse = ";")
  )
}

empty_target <- function() {
  tibble::tibble(
    miRNA_query = character(),
    target_type = character(),
    database = character(),
    SYMBOL = character(),
    ENTREZID = character(),
    ENSEMBL = character(),
    support_type = character(),
    experiment = character(),
    pubmed_id = character(),
    evidence_grade = character()
  )
}

empty_summary <- function() {
  tibble::tibble(
    miRNA_query = character(),
    target_type = character(),
    SYMBOL = character(),
    ENTREZID = character(),
    ENSEMBL = character(),
    database_n = integer(),
    database_list = character(),
    evidence_grade = character(),
    support_type_list = character(),
    experiment_list = character(),
    pubmed_id_list = character()
  )
}

query_target <- function(mirnas, type) {
  
  mirnas <- unique(na.omit(as.character(mirnas)))
  mirnas <- mirnas[mirnas != ""]
  
  if (length(mirnas) == 0) {
    return(empty_target())
  }
  
  dbs <- if (type == "validated") {
    c("mirecords", "mirtarbase")
  } else {
    "predicted"
  }
  
  df <- dplyr::bind_rows(lapply(dbs, function(db) {
    
    res <- tryCatch({
      
      if (type == "validated") {
        
        get_multimir(
          org = species,
          mirna = mirnas,
          table = db,
          summary = FALSE,
          use.tibble = TRUE
        )
        
      } else {
        
        get_multimir(
          org = species,
          mirna = mirnas,
          table = "predicted",
          predicted.cutoff = predicted_cutoff,
          predicted.cutoff.type = predicted_cutoff_type,
          summary = FALSE,
          use.tibble = TRUE
        )
      }
      
    }, error = function(e) {
      message("[multiMiR error]")
      message("type: ", type)
      message("db: ", db)
      message("message: ", conditionMessage(e))
      NULL
    })
    
    if (is.null(res)) {
      tibble::tibble()
    } else {
      tibble::as_tibble(res@data)
    }
  }))
  
  if (nrow(df) == 0) {
    return(empty_target())
  }
  
  need_cols <- c(
    "mature_mirna_id",
    "database",
    "target_symbol",
    "target_entrez",
    "target_ensembl",
    "support_type",
    "experiment",
    "pubmed_id"
  )
  
  for (x in need_cols) {
    if (!x %in% colnames(df)) {
      df[[x]] <- NA
    }
  }
  
  df %>%
    dplyr::transmute(
      miRNA_query = norm_mirna(mature_mirna_id),
      target_type = type,
      database = database,
      SYMBOL = target_symbol,
      ENTREZID = as.character(target_entrez),
      ENSEMBL = target_ensembl,
      support_type = as.character(support_type),
      experiment = as.character(experiment),
      pubmed_id = as.character(pubmed_id),
      evidence_grade = dplyr::case_when(
        type != "validated" ~ NA_character_,
        stringr::str_detect(stringr::str_to_lower(support_type), "strong") ~ "Strong",
        stringr::str_detect(stringr::str_to_lower(support_type), "weak|less") ~ "Weak",
        TRUE ~ "Validated_no_grade"
      )
    ) %>%
    dplyr::filter(!is.na(SYMBOL), SYMBOL != "") %>%
    dplyr::distinct()
}

make_summary <- function(df) {
  
  if (nrow(df) == 0) {
    return(empty_summary())
  }
  
  if (evidence_filter != "all") {
    df <- df %>%
      dplyr::filter(
        target_type != "validated" |
          evidence_grade == evidence_filter
      )
  }
  
  if (nrow(df) == 0) {
    return(empty_summary())
  }
  
  df %>%
    dplyr::group_by(
      miRNA_query,
      target_type,
      SYMBOL,
      ENTREZID,
      ENSEMBL
    ) %>%
    dplyr::summarise(
      database_n = dplyr::n_distinct(database),
      database_list = paste_unique(database),
      evidence_grade = dplyr::case_when(
        any(evidence_grade == "Strong", na.rm = TRUE) ~ "Strong",
        any(evidence_grade == "Weak", na.rm = TRUE) ~ "Weak",
        any(target_type == "validated", na.rm = TRUE) ~ "Validated_no_grade",
        TRUE ~ NA_character_
      ),
      support_type_list = paste_unique(support_type),
      experiment_list = paste_unique(experiment),
      pubmed_id_list = paste_unique(pubmed_id),
      .groups = "drop"
    ) %>%
    dplyr::filter(
      target_type != "predicted" |
        database_n >= min_db_support
    )
}

make_strategy_target <- function(search_strategy, mirnas, validated_df, predicted_df) {
  
  if (search_strategy == "validated_only") {
    
    validated_df
    
  } else if (search_strategy == "predicted_only") {
    
    predicted_df
    
  } else if (search_strategy == "validated_predicted") {
    
    dplyr::bind_rows(
      validated_df,
      predicted_df
    )
    
  } else if (search_strategy == "validated_first_missing_predicted") {
    
    missing <- setdiff(
      mirnas,
      unique(validated_df$miRNA_query)
    )
    
    predicted_missing <- predicted_df %>%
      dplyr::filter(miRNA_query %in% missing)
    
    dplyr::bind_rows(
      validated_df,
      predicted_missing
    )
    
  } else {
    
    stop("search_strategy 값이 올바르지 않습니다: ", search_strategy)
  }
}

# =========================
# Run
# =========================

for (input_file in input_files) {
  
  output_dir <- file.path(
    dirname(input_file),
    "target"
  )

  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
    if (!dir.exists(output_dir)) {
    stop("target 폴더 생성 실패: ", output_dir)
  }

  if (file.access(output_dir, 2) != 0) {
    stop("target 폴더에 쓰기 권한이 없습니다: ", output_dir)
  }

  mirna_df <- read.csv(
    input_file,
    check.names = FALSE
  )
  
  colnames(mirna_df) <- trimws(colnames(mirna_df))
  
  if (!"miRNA" %in% colnames(mirna_df)) {
    colnames(mirna_df)[1] <- "miRNA"
  }
  
  mirna_df <- mirna_df %>%
    dplyr::mutate(
      input_miRNA_id = norm_mirna(miRNA)
    )
  
  mirnas <- unique(mirna_df$input_miRNA_id)
  mirnas <- mirnas[!is.na(mirnas) & mirnas != ""]
  
  validated_df <- query_target(mirnas, "validated")
  predicted_df <- query_target(mirnas, "predicted")
  
  for (search_strategy in search_strategies) {
    
    target_df <- make_strategy_target(
      search_strategy = search_strategy,
      mirnas = mirnas,
      validated_df = validated_df,
      predicted_df = predicted_df
    )
    
    target_summary <- make_summary(target_df)
    
    result_df <- mirna_df %>%
      dplyr::left_join(
        target_summary,
        by = c("input_miRNA_id" = "miRNA_query")
      ) %>%
      dplyr::select(
        -input_miRNA_id,
        target_type,
        evidence_grade,
        SYMBOL,
        ENTREZID,
        ENSEMBL,
        database_n,
        database_list,
        support_type_list,
        experiment_list,
        pubmed_id_list,
        dplyr::everything()
      ) %>%
      dplyr::distinct()
    
    target_file_path <- file.path(
      output_dir,
      paste0("miRNA_target_", search_strategy, ".csv")
    )
    
    readr::write_csv(
      result_df,
      target_file_path
    )
    
    update_strategy_names(
      target_root = output_dir,
      strategy_nm = search_strategy,
      target_file_path = target_file_path
    )
  }
}