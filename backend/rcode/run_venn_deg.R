args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 10L || length(args) > 14L ||
    (length(args) - 6L) %% 2L != 0L) {
  stop(
    paste0(
      "Usage: Rscript run_venn_deg.R <workspace> <method_name> ",
      "<data_type> <direction> <region_type> <id_column> ",
      "<source_method> <combo> ... (2-4 sets)"
    ),
    call. = FALSE
  )
}

if (!requireNamespace("ggplot2", quietly = TRUE) ||
    !requireNamespace("ggVennDiagram", quietly = TRUE)) {
  stop("R packages 'ggplot2' and 'ggVennDiagram' are required.", call. = FALSE)
}

workspace <- args[[1]]
method_name <- args[[2]]
venn_data_type <- tolower(args[[3]])
direction <- tolower(args[[4]])
region_type <- tolower(args[[5]])
id_column <- trimws(args[[6]])
source_table <- matrix(args[-seq_len(6L)], ncol = 2L, byrow = TRUE)
source_methods <- source_table[, 1L]
source_combos <- source_table[, 2L]
labels <- paste(source_methods, source_combos, sep = "_")

if (!venn_data_type %in% c("deg", "mirna")) {
  stop("data_type must be 'deg' or 'mirna'.", call. = FALSE)
}
if (!direction %in% c("all", "up", "down")) {
  stop("direction must be 'all', 'up', or 'down'.", call. = FALSE)
}
if (!region_type %in% c("only", "and")) {
  stop("region_type must be 'only' or 'and'.", call. = FALSE)
}
if (!nzchar(id_column)) {
  stop("id_column is required.", call. = FALSE)
}

output_root <- file.path(workspace, "csv-files", "output")
output_dir <- file.path(output_root, method_name)
result_relative_dir <- if (venn_data_type == "mirna") {
  "deg-miRNA"
} else {
  "deg"
}
result_file_name <- if (venn_data_type == "mirna") {
  "filtered_miRNA_list.csv"
} else {
  "filtered_gene_list.csv"
}
source_files <- file.path(
  output_root,
  source_methods,
  result_relative_dir,
  source_combos,
  result_file_name
)
names(source_files) <- labels

safe_token <- function(value) {
  value <- toupper(gsub("[^A-Za-z0-9]+", "_", trimws(value)))
  gsub("(^_+|_+$)", "", value)
}

safe_labels <- vapply(labels, safe_token, character(1))
if (any(!nzchar(safe_labels)) || anyDuplicated(safe_labels)) {
  stop("Venn labels must be unique after filename sanitization.", call. = FALSE)
}

missing_files <- source_files[!file.exists(source_files)]
if (length(missing_files)) {
  stop(
    "Missing DEG input files: ",
    paste(unname(missing_files), collapse = ", "),
    call. = FALSE
  )
}

output_root_normalized <- normalizePath(
  output_root,
  winslash = "/",
  mustWork = TRUE
)
source_files_normalized <- normalizePath(
  source_files,
  winslash = "/",
  mustWork = TRUE
)
if (any(!startsWith(source_files_normalized, paste0(output_root_normalized, "/")))) {
  stop("Every DEG input file must be inside the workspace output folder.", call. = FALSE)
}
source_files <- source_files_normalized
names(source_files) <- labels

raw_sets <- lapply(source_files, function(file) {
  read.csv(
    file,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    fileEncoding = "UTF-8-BOM"
  )
})

find_column <- function(data, requested, required = TRUE) {
  hits <- which(toupper(names(data)) == toupper(requested))
  if (length(hits) == 1L) return(names(data)[hits])
  if (required) {
    stop("Column '", requested, "' was not found exactly once.", call. = FALSE)
  }
  NULL
}

if (any(vapply(raw_sets, ncol, integer(1)) < 1L)) {
  stop("Every selected DEG file must contain at least one column.", call. = FALSE)
}

clean_set <- function(data, label) {
  actual_id <- find_column(data, id_column)
  lfc_column <- find_column(data, "log2FoldChange")

  ids <- trimws(as.character(data[[actual_id]]))
  ids <- sub("\\.0+$", "", ids)
  keep <- !is.na(ids) & nzchar(ids) & toupper(ids) != "NA"

  clean <- data.frame(
    id = ids[keep],
    log2FoldChange = suppressWarnings(as.numeric(data[[lfc_column]][keep])),
    stringsAsFactors = FALSE
  )

  duplicate_count <- sum(duplicated(clean$id))
  if (duplicate_count) {
    warning(label, ": removed ", duplicate_count, " duplicated identifier row(s).")
  }
  clean[!duplicated(clean$id), , drop = FALSE]
}

deg_data <- Map(clean_set, raw_sets, labels)
names(deg_data) <- safe_labels

if (dir.exists(output_dir)) {
  unlink(output_dir, recursive = TRUE)
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

make_sets <- function() {
  lapply(deg_data, function(data) {
    if (direction == "up") {
      data <- data[!is.na(data$log2FoldChange) & data$log2FoldChange > 0, ]
    } else if (direction == "down") {
      data <- data[!is.na(data$log2FoldChange) & data$log2FoldChange < 0, ]
    }
    unique(data$id)
  })
}

plots_dir <- file.path(output_dir, "plots")
deg_dir <- file.path(output_dir, result_relative_dir)
dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(deg_dir, recursive = TRUE, showWarnings = FALSE)

set_palette <- c("#087E8B", "#E09F3E", "#C44536", "#5B5F97")
combo_names <- character()
region_summaries <- list()

write_gene_set <- function(ids, combo) {
  selected <- data.frame(ids, stringsAsFactors = FALSE)
  names(selected) <- id_column
  combo_dir <- file.path(deg_dir, combo)
  dir.create(combo_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(
    selected,
    file.path(combo_dir, result_file_name),
    row.names = FALSE,
    na = ""
  )
}

sets <- make_sets()
names(sets) <- safe_labels

venn_plot <- ggVennDiagram::ggVennDiagram(
  sets,
  label_alpha = 0,
  edge_size = 0.8,
  set_size = 4,
  set_color = set_palette[seq_along(sets)]
) +
  ggplot2::scale_fill_gradient(low = "#F7F7F2", high = "#C44536") +
  ggplot2::theme(legend.position = "none")

ggplot2::ggsave(
  file.path(plots_dir, paste0("venn_", direction, ".png")),
  venn_plot, width = 8, height = 7, dpi = 300, bg = "white"
)
ggplot2::ggsave(
  file.path(plots_dir, paste0("venn_", direction, ".pdf")),
  venn_plot, width = 8, height = 7, bg = "white"
)

membership <- data.frame(id = sort(unique(unlist(sets))), stringsAsFactors = FALSE)
names(membership)[1] <- id_column
for (label in names(sets)) {
  membership[[label]] <- membership[[id_column]] %in% sets[[label]]
}
write.csv(
  membership,
  file.path(output_dir, paste0("membership_", direction, ".csv")),
  row.names = FALSE
)

venn <- ggVennDiagram::Venn(sets)
regions <- ggVennDiagram::process_region_data(
  venn,
  specific = TRUE
)
is_intersection <- grepl("/", regions$name, fixed = TRUE)
regions <- if (region_type == "only") {
  regions[!is_intersection, , drop = FALSE]
} else {
  regions[is_intersection, , drop = FALSE]
}
summaries <- list()

for (i in seq_len(nrow(regions))) {
  included <- strsplit(regions$name[i], "/", fixed = TRUE)[[1]]
  region <- if (length(included) == 1L) {
    paste0(included, "_ONLY")
  } else {
    paste(included, collapse = "_AND_")
  }
  combo <- paste0(toupper(direction), "_", region)
  ids <- sort(unique(regions$item[[i]]))
  write_gene_set(ids, combo)
  combo_names <- c(combo_names, combo)

  region_summary <- data.frame(
    direction = toupper(direction),
    combo = combo,
    n_items = length(ids),
    stringsAsFactors = FALSE
  )
  summaries[[length(summaries) + 1L]] <- region_summary
}

region_summaries[[direction]] <- do.call(rbind, summaries)

combo_names <- unique(combo_names)
write.csv(
  data.frame(combo = combo_names, stringsAsFactors = FALSE),
  file.path(deg_dir, "combo_names.csv"),
  row.names = FALSE
)
write.csv(
  do.call(rbind, region_summaries),
  file.path(output_dir, "region_sizes.csv"),
  row.names = FALSE
)
write.csv(
  data.frame(
    label = safe_labels,
    display_label = labels,
    data_type = rep(venn_data_type, length(labels)),
    direction = rep(direction, length(labels)),
    region_type = rep(region_type, length(labels)),
    source_id_column = rep(id_column, length(labels)),
    source_file = unname(source_files),
    stringsAsFactors = FALSE
  ),
  file.path(output_dir, "venn_info.csv"),
  row.names = FALSE
)

message("Venn analysis completed: ", normalizePath(output_dir))
cat("VENN_RESULT_DIR=", normalizePath(output_dir, winslash = "/"), "\n", sep = "")
