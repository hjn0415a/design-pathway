args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 5) {
  stop("Usage: Rscript run_go_dotplot.R <workspace> <method> <showCategory> <plot_width> <plot_height> [database]")
}

workspace <- args[[1]]
method <- args[[2]]
show_category <- as.integer(args[[3]])
plot_width <- as.numeric(args[[4]])
plot_height <- as.numeric(args[[5]])
database <- if (length(args) >= 6) args[[6]] else "GO"

if (!database %in% c("GO", "Reactome")) {
  stop(paste("Unsupported enrichment database:", database))
}

if (is.na(show_category) || show_category < 1) {
  stop("showCategory must be an integer greater than or equal to 1.")
}

if (is.na(plot_width) || plot_width <= 0 || is.na(plot_height) || plot_height <= 0) {
  stop("Plot width and height must be positive numbers.")
}

suppressPackageStartupMessages({
  library(enrichplot)
  library(ggplot2)
})

deg_path <- file.path(workspace, "csv-files", "output", method, "deg")
combo_csv_path <- file.path(deg_path, "combo_names.csv")

if (!file.exists(combo_csv_path)) {
  stop(paste("Combo CSV file not found:", combo_csv_path))
}

combo_names <- read.csv(
  combo_csv_path,
  stringsAsFactors = FALSE,
  check.names = FALSE
)[["combo"]]

created_count <- 0L

analysis_targets <- if (database == "Reactome") {
  data.frame(
    directory = "Reactome",
    prefix_suffix = "Reactome",
    stringsAsFactors = FALSE
  )
} else {
  data.frame(
    directory = c("BP", "CC", "MF"),
    prefix_suffix = c("GO_BP", "GO_CC", "GO_MF"),
    stringsAsFactors = FALSE
  )
}

for (combo_name in combo_names) {
  for (target_index in seq_len(nrow(analysis_targets))) {
    target_dir <- analysis_targets$directory[[target_index]]
    prefix_suffix <- analysis_targets$prefix_suffix[[target_index]]
    analysis_dir <- file.path(deg_path, combo_name, target_dir)
    file_prefix <- paste(method, combo_name, prefix_suffix, sep = "_")
    rds_path <- file.path(
      analysis_dir,
      paste0(file_prefix, "_enrichResult.rds")
    )

    if (!file.exists(rds_path)) {
      message("[SKIP] GO analysis result not found: ", rds_path)
      next
    }

    ego <- tryCatch(
      readRDS(rds_path),
      error = function(e) {
        message("[ERROR] Failed to read ", rds_path, ": ", conditionMessage(e))
        NULL
      }
    )

    if (is.null(ego) || is.null(ego@result) || nrow(ego@result) == 0) {
      message("[SKIP] Empty GO analysis result: ", rds_path)
      next
    }

    plot_path <- file.path(
      analysis_dir,
      paste0(file_prefix, "_dotplot.svg")
    )

    tryCatch({
      plot <- dotplot(
        ego,
        showCategory = show_category,
        x = "GeneRatio",
        color = "p.adjust"
      ) + ggtitle(paste("Dotplot for", file_prefix))

      ggsave(
        plot_path,
        plot,
        width = plot_width,
        height = plot_height,
        device = "svg"
      )

      created_count <- created_count + 1L
      message("[OK] Saved: ", plot_path)
    }, error = function(e) {
      message("[ERROR] Failed to create ", plot_path, ": ", conditionMessage(e))
    })
  }
}

if (created_count == 0L) {
  stop(paste("No", database, "dotplots were created. Run the analysis first and check its results."))
}

message("Created ", created_count, " ", database, " dotplot(s).")
