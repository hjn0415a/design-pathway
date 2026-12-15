
workspace <- "C:\\Users\\qlcsk\\Desktop\\Designpathway\\design-pathway/backend\\users\\03bd6e8a-39fb-11f1-a97a-0242ac120002"
method <- "wald_case_control"
combo_name <- "FC2_p0.005"
ontology <- "BP"
pathway_id <- "GO:0043603"
width <- 8
height <- 10
pathway_geneid_type <-"SYMBOL"

  library(pheatmap)
  library(RColorBrewer)
  library(DESeq2)
  library(clusterProfiler)


# --- Path Construction ---
method_path <- file.path(workspace, "csv-files", "output", method)
combo_path <- file.path(method_path, "deg", combo_name)
ont_path <- file.path(combo_path, ontology)

# 1. enrichment_ GO pathway 결과가 나와있는 파일일
enrich_rds_file <- file.path(ont_path, paste0(paste(method, combo_name, "GO", ontology, sep = "_"), "_enrichResult.rds"))

# 2. filtered_gene_list-> symbol, main col에 대한 정보가 있는 파일
# Assuming the bug in run_enrichplot.R is fixed or this is the intended path structure
map_file <- file.path(method_path, "deg",combo_name,paste0("filtered_gene_list.csv"))

# 3. RLD file -> 이 파일은 수치에 대한 값이 나와 있는 파일(각 유전자가 얼마의 수치를 가지고 있는지)
rld_file <- file.path(method_path, paste0("rld_", method, ".rds"))

# --- File Existence Check --- 파일들 전부 잘 있는지 확인인
cat("Checking for file:", enrich_rds_file, "\n")
if (!file.exists(enrich_rds_file)) {
  stop(paste("Enrichment RDS file not found:", enrich_rds_file))
}
cat("Checking for file:", map_file, "\n")
if (!file.exists(map_file)) {
  stop(paste("map file not found:", map_file))
}
cat("Checking for file:", rld_file, "\n")
if (!file.exists(rld_file)) {
  stop(paste("RLD file not found:", rld_file))
}
cat("Loading data...\n")






#ego 파일-> GO 결과 table
ego <- readRDS(enrich_rds_file)

#map_df -> filtered_gene_list 파일 테이블
map_df <- read.csv(map_file, stringsAsFactors = FALSE, check.names=FALSE)


#rld -> 각 유전자의 수치데이터가 있는 데이터
rld <- readRDS(rld_file)
print(map_df)
# --- Gene ID Extraction from Pathway ---
cat("Extracting genes from pathway:", pathway_id, "\n")



#Pathway_row -> 내가 타겟하는 pathwayID(GO_ID)와 일치하는 테이블의 행을 전부 가져옴
pathway_row <- ego@result[ego@result$ID == pathway_id, ]
if (nrow(pathway_row) == 0) {
  stop(paste("Pathway ID", pathway_id, "not found in the enrichment result."))
}


#ids_str -> pathway_row에 들어있는 pathway에 있는 유전자 ID (symbol or ENTREZID or TAIR)
ids_str <- pathway_row$geneID[1]

#pathway ids -> 해당 유전자들의 글자를 /를 기준으로 리스트로 만드는 과정
pathway_ids <- strsplit(ids_str, "/")[[1]]

# --- ID Mapping ---
cat("Mapping Entrez IDs to ENSG IDs and Gene Symbols from map file...\n")

# SYMBOL ID column in map is character for matching
if (!"SYMBOL" %in% names(map_df)) {
    stop("'SYMBOL' column not found in the entrez map file.")
}
map_df[[pathway_geneid_type]] <- as.character(map_df[[pathway_geneid_type]])
pathway_ids <- as.character(pathway_ids)

# target_genes_df -> gene ID가 있는 gene들을 map_df에 matchimg을 해서 그 행만 남겨둠.
target_genes_df <- map_df[map_df[[pathway_geneid_type]] %in% pathway_ids, ]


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
### geneID로 매칭된 target_genes_df를 두고, 여기서 SYMBOL이랑 maincolumn(첫번째 열)의 데이터만 이용해서 그림을 그림 
main_col <- colnames(target_genes_df)[1]
symbol_col <- "SYMBOL"

if (is.na(main_col)) {
    stop("Could not find an ENSEMBL ID column n the  map file.")
}
if (is.na(symbol_col)) {
    stop("Could not find a Gene Symbol column (e.g., 'symbol', 'gene_name') in the map file.")
}



######target_ensg_ids -> main 컬럼 ID 추출
target_ensg_ids <- unique(na.omit(target_genes_df[[main_col]]))
cat("target_ensg_ids:", target_ensg_ids, "\n")
# Create a map from ENSG ID to Symbol for labeling the heatmap


ensg_to_symbol_map <- setNames(target_genes_df[[symbol_col]], target_genes_df[[main_col]])
#ensg_to_symbol_map <- ensg_to_symbol_map[!is.na(names(ensg_to_symbol_map))] # remove NAs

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


#rld 파일에 target_ensg_ids에 행을 넣는 것!
heatmap_matrix <- rld_matrix[rownames(rld_matrix) %in% target_ensg_ids, , drop = FALSE]

if (nrow(heatmap_matrix) == 0) {
  stop("Filtered heatmap matrix has 0 rows. No matching genes found.")
}

#####이 부분은 일단 ensg_to_symbol_map에 target_ensg_ids를 넣어서 반환되는 딕셔너리의 키값(symbol)을 찾음
#만약 그 값이 없으면 target_ensg_ids를 사용용
# Set heatmap rownames to symbols
heatmap_rownames <- ensg_to_symbol_map[rownames(heatmap_matrix)]
# If any symbol is missing, use the original ENSG ID
heatmap_rownames[heatmap_rownames == ""] <- rownames(heatmap_matrix)[heatmap_rownames == ""]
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

# Sanitize pathway_id for use in the filename
sanitized_pathway_id <- gsub(":", "_", pathway_id, ignore.case = FALSE)
# Construct the filename including all specified parts
file_name <- paste("pathway_heatmap", method, combo_name, ontology, sanitized_pathway_id, sep = "_")
output_file <- file.path(output_dir, paste0(file_name, ".svg"))
cat("Generating heatmap...\n")
# Generate heatmap
svg(output_file, width = width, height = height)
pheatmap(heatmap_matrix,
         scale = "row",
         show_rownames = TRUE,
         annotation_col = annotation_col,
         fontsize_row = 8,
         color = colorRampPalette(c("#6699e0", "white", "#e06666"))(100),
         main = paste("Heatmap for Pathway:", method, combo_name, ontology, pathway_row$Description[1])
         )
dev.off()
cat("Heatmap saved to:", output_file, "\n")
