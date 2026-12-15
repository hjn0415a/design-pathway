workspace <- "C:\\Users\\qlcsk\\Desktop\\Designpathway\\design-pathway/backend\\users\\b1b95458-e4fc-11f0-a9c9-0242ac120002\\"
method <- "wald_case_control"
combo_name <- "FC2_p0.05"
ontology <-   "BP"
pathway_id <-  "GO:0007601"
width <- 8
height <- 10


  library(pheatmap)
  library(RColorBrewer)
  library(DESeq2)
  library(clusterProfiler)

# --- Path Construction ---
method_path <- file.path(workspace, "csv-files", "output", method)
combo_path <- file.path(method_path, "deg", combo_name)
ont_path <- file.path(combo_path, ontology)

# 1. Enrichment result RDS file
enrich_rds_file <- file.path(ont_path, paste0(paste(method, combo_name, "GO", ontology, sep = "_"), "_enrichResult.rds"))

# 2. Entrez map file
# Assuming the bug in run_enrichplot.R is fixed or this is the intended path structure
entrez_map_file <- file.path(combo_path, paste0(paste(method, combo_name, sep = "_"), "_entrez.csv"))

# 3. RLD file
rld_file <- file.path(method_path, paste0("rld_", method, ".rds"))

# --- File Existence Check ---
cat("Checking for file:", enrich_rds_file, "\n")
if (!file.exists(enrich_rds_file)) {
  stop(paste("Enrichment RDS file not found:", enrich_rds_file))
}
cat("Checking for file:", entrez_map_file, "\n")
if (!file.exists(entrez_map_file)) {
  stop(paste("Entrez map file not found:", entrez_map_file))
}
cat("Checking for file:", rld_file, "\n")
if (!file.exists(rld_file)) {
  stop(paste("RLD file not found:", rld_file))
}
cat("Loading data...\n")
ego <- readRDS(enrich_rds_file)
entrez_map_df <- read.csv(entrez_map_file, stringsAsFactors = FALSE, check.names=FALSE)
rld <- readRDS(rld_file)

# --- Gene ID Extraction from Pathway ---
cat("Extracting genes from pathway:", pathway_id, "\n")
pathway_row <- ego@result[ego@result$ID == pathway_id, ]
if (nrow(pathway_row) == 0) {
  stop(paste("Pathway ID", pathway_id, "not found in the enrichment result."))
}

entrez_ids_str <- pathway_row$geneID[1]
pathway_entrez_ids <- strsplit(entrez_ids_str, "/")[[1]]

# --- ID Mapping ---
cat("Mapping Entrez IDs to ENSG IDs and Gene Symbols from map file...\n")

# Ensure Entrez ID column in map is character for matching
if (!"Entrez.ID" %in% names(entrez_map_df)) {
    stop("'Entrez.ID' column not found in the entrez map file.")
}
entrez_map_df$Entrez.ID <- as.character(entrez_map_df$Entrez.ID)
pathway_entrez_ids <- as.character(pathway_entrez_ids)

# Filter the map file for the genes in the pathway
target_genes_df <- entrez_map_df[entrez_map_df$Entrez.ID %in% pathway_entrez_ids, ]

if (nrow(target_genes_df) == 0) {
    stop("No matching genes found in the entrez map file for the selected pathway.")
}



dup_entrez <- target_genes_df$Entrez.ID[
  duplicated(target_genes_df$Entrez.ID)
]

if (length(dup_entrez) > 0) {
  stop(
    "ERROR: Multiple ENSG mapped to the same Entrez ID detected.\n",
    "Entrez IDs:\n",
    paste(unique(dup_entrez), collapse = ", ")
  )
}



# --- Identify ENSG ID and Symbol columns ---
# User wants to use ENSG for indexing and Symbol for labels.
# Let's find the columns dynamically.
ensg_col <- grep("^(gene_id|geneid)$", names(target_genes_df), ignore.case = TRUE, value = TRUE)[1]
symbol_col <- grep("^(symbol|gene_name|gene.symbol)$", names(target_genes_df), ignore.case = TRUE, value = TRUE)[1]

if (is.na(ensg_col)) {
    stop("Could not find an ENSG ID column (e.g., 'gene_id', 'Geneid') in the entrez map file.")
}
if (is.na(symbol_col)) {
    stop("Could not find a Gene Symbol column (e.g., 'symbol', 'gene_name') in the entrez map file.")
}

target_ensg_ids <- unique(na.omit(target_genes_df[[ensg_col]]))
# Create a map from ENSG ID to Symbol for labeling the heatmap
ensg_to_symbol_map <- setNames(target_genes_df[[symbol_col]], target_genes_df[[ensg_col]])
ensg_to_symbol_map <- ensg_to_symbol_map[!is.na(names(ensg_to_symbol_map))] # remove NAs

if (length(target_ensg_ids) == 0) {
    stop("No valid ENSG IDs found for the pathway genes.")
}

# --- Data Filtering for Heatmap ---
cat("Filtering expression data for selected genes...\n")
rld_matrix <- assay(rld)

# Check if rld object rownames are ENSG IDs
if (!any(target_ensg_ids %in% rownames(rld_matrix))) {
    stop("None of the ENSG IDs from the pathway were found as rownames in the RLD object. Please check if the RLD object is indexed by ENSG IDs.")
}

heatmap_matrix <- rld_matrix[rownames(rld_matrix) %in% target_ensg_ids, , drop = FALSE]

if (nrow(heatmap_matrix) == 0) {
  stop("Filtered heatmap matrix has 0 rows. No matching genes found.")
}

# Set heatmap rownames to symbols
heatmap_rownames <- ensg_to_symbol_map[rownames(heatmap_matrix)]
# If any symbol is missing, use the original ENSG ID
heatmap_rownames[is.na(heatmap_rownames)] <- rownames(heatmap_matrix)[is.na(heatmap_rownames)]
rownames(heatmap_matrix) <- heatmap_rownames


# --- Heatmap Generation ---
# Annotation for columns (samples)
annotation_col <- data.frame(
  Condition = colData(rld)$condition,
  row.names = colnames(rld)
)
output_dir <- file.path(ont_path, "heatmap")
# Output file
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

output_file <- file.path(output_dir, paste0("pathway_heatmap_", gsub(":", "_", pathway_id), ".svg"))
cat("Generating heatmap...\n")
# Generate heatmap
svg(output_file, width = width, height = height)
pheatmap(heatmap_matrix,
         scale = "row",
         show_rownames = TRUE,
         annotation_col = annotation_col,
         fontsize_row = 8,
         color = colorRampPalette(c("#6699e0", "white", "#e06666"))(100),
         main = paste("Heatmap for Pathway:", pathway_row$Description[1])
         )
dev.off()
cat("Heatmap saved to:", output_file, "\n")
