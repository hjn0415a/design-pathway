args <- commandArgs(trailingOnly=TRUE)

if (length(args) < 12) {
  stop(paste0(
    "Usage: Rscript run_pathway_heatmap.R \\\n",
    "<workspace> <method> <combo_name> <ontology> <pathway_id> \\\n",
    "<width> <height> <pathway_geneid_type> <color_low> <color_high> \\\n",
    "<fontsize_row> <fontsize_col> [database]"
  ))
}

workspace <- args[[1]]
method <- args[[2]]
combo_name <- args[[3]]
ontology <- args[[4]]
pathway_id <- args[[5]]
width <- as.numeric(args[[6]])
height <- as.numeric(args[[7]])
pathway_geneid_type <- args[[8]]

# 고급 디자인 옵션
color_low <- args[[9]]
color_high <- args[[10]]
fontsize_row <- as.integer(args[[11]])
fontsize_col <- as.integer(args[[12]])
database <- if (length(args) >= 13) args[[13]] else "GO"

if (!database %in% c("GO", "Reactome")) {
  stop(paste("Unsupported enrichment database:", database))
}

suppressPackageStartupMessages({
  library(pheatmap)
  library(RColorBrewer)
  library(DESeq2)
  library(clusterProfiler)
  library(org.Hs.eg.db) # Assuming Human organism, adjust if necessary
})

# --- Path Construction ---
method_path <- file.path(workspace, "csv-files", "output", method)
combo_path <- file.path(method_path, "deg", combo_name)
analysis_name <- if (database == "Reactome") "Reactome" else ontology
analysis_path <- file.path(combo_path, analysis_name)

# 1. Enrichment result RDS file
prefix_suffix <- if (database == "Reactome") {
  "Reactome"
} else {
  paste("GO", ontology, sep = "_")
}
file_prefix <- paste(method, combo_name, prefix_suffix, sep = "_")
enrich_rds_file <- file.path(
  analysis_path,
  paste0(file_prefix, "_enrichResult.rds")
)

# 2. Entrez map file
# Assuming the bug in run_enrichplot.R is fixed or this is the intended path structure
map_file <- file.path(method_path, "deg",combo_name,paste0("filtered_gene_list.csv"))

# 3. Expression input (prefer RLD, otherwise use uploaded CSV)
rld_file <- file.path(method_path, paste0("rld_", method, ".rds"))
merged_file <- file.path(method_path, paste0("merged_results_", method, ".csv"))

# --- File Existence Check ---
cat("Checking for file:", enrich_rds_file, "\n")
if (!file.exists(enrich_rds_file)) {
  stop(paste("Enrichment RDS file not found:", enrich_rds_file))
}
cat("Checking for file:", map_file, "\n")
if (!file.exists(map_file)) {
  stop(paste("map file not found:", map_file))
}
cat("Checking for file:", rld_file, "\n")
if (!file.exists(rld_file) && !file.exists(merged_file)) {
  stop(paste("Expression input not found. Expected RLD or CSV:", rld_file, merged_file))
}
cat("Loading data...\n")
ego <- readRDS(enrich_rds_file)
map_df <- read.csv(map_file, stringsAsFactors = FALSE, check.names=FALSE)
if (file.exists(rld_file)) {
  rld <- readRDS(rld_file)
  expression_matrix <- assay(rld)
  annotation_col <- data.frame(
    Condition = colData(rld)$condition,
    row.names = colnames(rld)
  )
} else {
  merged_results <- read.csv(merged_file, stringsAsFactors = FALSE, check.names = FALSE)
  if (nrow(merged_results) < 2L) {
    stop("Expression CSV must contain a group row and at least one gene row.")
  }
  # Same CSV convention as run_heatmap.R: the first data row holds sample groups.
  group_row <- unlist(merged_results[1, ], use.names = FALSE)
  sample_columns <- which(!is.na(group_row) & trimws(group_row) != "")
  sample_columns <- setdiff(sample_columns, 1L)
  if (!length(sample_columns)) {
    stop("No sample columns with group labels found in the first CSV data row.")
  }
  data_body <- merged_results[-1, , drop = FALSE]
  expression_matrix <- as.matrix(data_body[, sample_columns, drop = FALSE])
  storage.mode(expression_matrix) <- "numeric"
  rownames(expression_matrix) <- as.character(data_body[[1]])
  annotation_col <- data.frame(
    Condition = group_row[sample_columns],
    row.names = colnames(expression_matrix)
  )
}
print(map_df)
# --- Gene ID Extraction from Pathway ---
cat("Extracting genes from pathway:", pathway_id, "\n")
pathway_row <- ego@result[ego@result$ID == pathway_id, ]
if (nrow(pathway_row) == 0) {
  stop(paste("Pathway ID", pathway_id, "not found in the enrichment result."))
}

ids_str <- pathway_row$geneID[1]
pathway_ids <- strsplit(ids_str, "/")[[1]]

# --- ID Mapping ---
cat("Mapping Entrez IDs to ENSG IDs and Gene Symbols from map file...\n")

# SYMBOL ID column in map is character for matching
map_df[[pathway_geneid_type]] <- as.character(map_df[[pathway_geneid_type]])
pathway_ids <- as.character(pathway_ids)

# Filter the map file for the genes in the pathway
target_genes_df <- map_df[map_df[[pathway_geneid_type]] %in% pathway_ids, , drop = FALSE]


cols_to_check <- c( "ENTREZID", "ENSEMBL","TAIR",pathway_geneid_type)

# map_df에 해당 컬럼들이 실제로 존재하는지 확인 후 체크
cols_to_check <- intersect(cols_to_check, names(target_genes_df))

for (col in cols_to_check) {
  # NA 값을 제외한 순수 데이터 중 중복 확인
  valid_values <- na.omit(target_genes_df[[col]])
  duplicates <- valid_values[duplicated(valid_values)]
  
  if (length(duplicates) > 0) {
    unique_dups <- unique(duplicates)
    stop(paste0(
      "\n[ERROR] 중복된 ID가 감지되었습니다!",
      "\n컬럼명: ", col,
      "\n중복된 값 개수: ", length(unique_dups), "개",
      "\n해당 값: ", paste(head(unique_dups, 10), collapse = ", "), 
      if(length(unique_dups) > 10) " ... (외 생략)" else ""
    ))
  }
}

cat("Success: 모든 유전자 ID(SYMBOL, ENTREZID, ENSEMBL)에 중복이 없음을 확인했습니다.\n")

if (nrow(target_genes_df) == 0) {
    stop("No matching genes found in the entrez map file for the selected pathway.")
}



dup <- target_genes_df$SYMBOL[
  duplicated(target_genes_df$SYMBOL)
]
dup <- dup[!is.na(dup) & trimws(dup) != ""]

if (length(dup) > 0) {
  stop(
    "ERROR: Multiple ENSG mapped to the same Entrez ID detected.\n",
    "Entrez IDs:\n",
    paste(unique(dup), collapse = ", ")
  )
}

# --- Identify ENSG ID and Symbol columns ---
# User wants to use ENSG for indexing and Symbol for labels.
# Let's find the columns dynamically.
main_col <- colnames(target_genes_df)[1]
symbol_col <- "SYMBOL"

if (is.na(main_col)) {
    stop("Could not find an ENSEMBL ID column n the  map file.")
}
if (is.na(symbol_col)) {
    stop("Could not find a Gene Symbol column (e.g., 'symbol', 'gene_name') in the map file.")
}

target_ensg_ids <- if (pathway_geneid_type == main_col) {
  unique(na.omit(pathway_ids))
} else {
  unique(na.omit(target_genes_df[[main_col]]))
}
cat("target_ensg_ids:", target_ensg_ids, "\n")
# Create a map from ENSG ID to Symbol for labeling the heatmap
ensg_to_symbol_map <- if (symbol_col %in% names(target_genes_df)) {
  setNames(target_genes_df[[symbol_col]], target_genes_df[[main_col]])
} else {
  setNames(character(0), character(0))
}
#ensg_to_symbol_map <- ensg_to_symbol_map[!is.na(names(ensg_to_symbol_map))] # remove NAs

if (length(target_ensg_ids) == 0) {
    stop("No valid ENSG IDs found for the pathway genes.")
}

# --- Data Filtering for Heatmap ---
cat("Filtering expression data for selected genes...\n")
# Match pathway genes against the original IDs from either expression input.
if (!any(target_ensg_ids %in% rownames(expression_matrix))) {
    stop("None of the pathway gene IDs matched the expression matrix row IDs. Check the first mapping column and expression input IDs.")
}

heatmap_matrix <- expression_matrix[rownames(expression_matrix) %in% target_ensg_ids, , drop = FALSE]

if (nrow(heatmap_matrix) == 0) {
  stop("Filtered heatmap matrix has 0 rows. No matching genes found.")
}

# Set heatmap rownames to symbols
heatmap_rownames <- ensg_to_symbol_map[rownames(heatmap_matrix)]
# If any symbol is missing, use the original ENSG ID
missing_symbol <- is.na(heatmap_rownames) | trimws(heatmap_rownames) == ""
heatmap_rownames[missing_symbol] <- rownames(heatmap_matrix)[missing_symbol]
rownames(heatmap_matrix) <- heatmap_rownames


# --- Heatmap Generation ---
# Sample annotations were prepared together with the expression matrix.
output_dir <- file.path(analysis_path, "heatmap")
# Output file
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# Sanitize pathway_id for use in the filename
sanitized_pathway_id <- gsub(":", "_", pathway_id, ignore.case = FALSE)
# Construct the filename including all specified parts
file_name <- paste("pathway_heatmap", method, combo_name, analysis_name, sanitized_pathway_id, sep = "_")
output_file <- file.path(output_dir, paste0(file_name, ".svg"))
cat("Generating heatmap...\n")
# Generate heatmap
svg(output_file, width = width, height = height)
pheatmap(heatmap_matrix,
         scale = "row",
         show_rownames = TRUE,
         annotation_col = annotation_col,
         fontsize_row = fontsize_row, #ds
         fontsize_col = fontsize_col, #ds
         color = colorRampPalette(c(color_low, "White", color_high))(100),
         main = paste("Heatmap for Pathway:", method, combo_name, analysis_name, pathway_row$Description[1])
         )
dev.off()
cat("Heatmap saved to:", output_file, "\n")
