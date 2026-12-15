suppressPackageStartupMessages({
  library(multiMiR)
  library(dplyr)
  library(readr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("Usage: IDconversion_miRNA.R <workspace> <method> <species>")

workspace <- args[1]
method <- args[2]
species <- args[3]
if (!species %in% c("hsa", "mmu", "rno")) stop("species must be hsa, mmu, or rno")

input_root <- file.path(workspace, "csv-files", "output", method, "deg-miRNA")
combo_file <- file.path(input_root, "combo_names.csv")
if (!file.exists(combo_file)) stop("combo_names.csv not found: ", combo_file)

combos <- read_csv(combo_file, show_col_types = FALSE)[[1]]
input_files <- file.path(input_root, combos, "filtered_miRNA_list.csv")
if (any(!file.exists(input_files))) {
  stop("filtered_miRNA_list.csv not found: ", paste(input_files[!file.exists(input_files)], collapse = ", "))
}

normalize_mirna <- function(x) {
  x <- trimws(gsub("[_ ]+", "-", as.character(x)))
  sub(paste0("^", species, "-mir"), paste0(species, "-miR"), x, ignore.case = TRUE)
}

collapse_unique <- function(x) {
  x <- unique(na.omit(as.character(x)))
  x <- x[nzchar(x)]
  if (length(x)) paste(x, collapse = ";") else NA_character_
}

for (input_file in input_files) {
  input <- read_csv(input_file, show_col_types = FALSE)
  names(input) <- trimws(names(input))
  if (!"miRNA" %in% names(input)) names(input)[1] <- "miRNA"

  input <- input %>% mutate(.mirna_key = normalize_mirna(miRNA))
  mirnas <- unique(input$.mirna_key[!is.na(input$.mirna_key) & nzchar(input$.mirna_key)])
  if (!length(mirnas)) stop("No miRNA IDs found: ", input_file)

  targets <- get_multimir(
    org = species,
    mirna = mirnas,
    table = "mirtarbase",
    summary = FALSE,
    use.tibble = TRUE
  )@data %>% as_tibble()
  for (column in c("target_ensembl", "support_type", "experiment", "pubmed_id")) {
    if (!column %in% names(targets)) targets[[column]] <- NA_character_
  }

  targets <- targets %>%
    transmute(
      .mirna_key = normalize_mirna(mature_mirna_id),
      SYMBOL = target_symbol,
      ENTREZID = as.character(target_entrez),
      ENSEMBL = target_ensembl,
      support_type,
      experiment,
      pubmed_id
    ) %>%
    filter(!is.na(SYMBOL), nzchar(SYMBOL)) %>%
    group_by(.mirna_key, SYMBOL, ENTREZID, ENSEMBL) %>%
    summarise(
      target_type = "validated",
      species = .env$species,
      evidence_grade = collapse_unique(support_type),
      database_n = 1L,
      database_list = "mirtarbase",
      support_type_list = collapse_unique(support_type),
      experiment_list = collapse_unique(experiment),
      pubmed_id_list = collapse_unique(pubmed_id),
      .groups = "drop"
    )

  output_dir <- file.path(dirname(input_file), "target")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  input %>%
    left_join(targets, by = ".mirna_key") %>%
    select(
      -.mirna_key, target_type, species, evidence_grade, SYMBOL, ENTREZID,
      ENSEMBL, database_n, database_list, support_type_list, experiment_list,
      pubmed_id_list, everything()
    ) %>%
    distinct() %>%
    write_csv(file.path(output_dir, "miRNA_target_validated_only.csv"))

  write_csv(
    tibble(target_name = "miRNA_target_validated_only"),
    file.path(output_dir, "search_strategy_names.csv")
  )
}
