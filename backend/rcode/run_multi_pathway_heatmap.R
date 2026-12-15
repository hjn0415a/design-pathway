# Multi pathway heatmap. Single pathway plotting remains in run_pathway_heatmap.R.
# R: source this file, then call run_multi_pathway_heatmap(..., pathway_ids = c(...)).
# CLI: Rscript run_multi_pathway_heatmap.R <workspace> <method> <combo_name> 
#      <ontology> <database> <comma-separated-pathway_ids> <pathway_geneid_type>

run_multi_pathway_heatmap <- function(
  workspace, method, combo_name, ontology, database,
  pathway_ids, pathway_geneid_type
) {
  database <- match.arg(database, c("GO", "Reactome"))
  if (database == "GO") ontology <- match.arg(ontology, c("BP", "CC", "MF"))
  pathway_ids <- unique(trimws(as.character(pathway_ids)))
  pathway_ids <- pathway_ids[!is.na(pathway_ids) & nzchar(pathway_ids)]
  if (length(pathway_ids) < 2L) {
    stop("Multi heatmap requires at least two distinct pathway IDs.")
  }

  # 기존 Single 코드와 동일한 입력 경로
  method_dir <- file.path(workspace, "csv-files", "output", method)
  combo_dir <- file.path(method_dir, "deg", combo_name)
  analysis_name <- if (database == "GO") ontology else "Reactome"
  analysis_dir <- file.path(combo_dir, analysis_name)
  suffix <- if (database == "GO") paste0("GO_", ontology) else "Reactome"
  prefix <- paste(method, combo_name, suffix, sep = "_")
  input_files <- c(
    enrichment = file.path(analysis_dir, paste0(prefix, "_enrichResult.rds")),
    mapping = file.path(combo_dir, "filtered_gene_list.csv"),
    expression = file.path(method_dir, paste0("rld_", method, ".rds"))
  )
  missing_files <- input_files[!file.exists(input_files)]
  if (length(missing_files)) {
    stop("Missing input files:\n", paste(missing_files, collapse = "\n"))
  }

  packages <- c("ComplexHeatmap", "circlize", "SummarizedExperiment", "DESeq2", "clusterProfiler")
  for (package in packages) {
    if (!requireNamespace(package, quietly = TRUE)) {
      stop("Required R package is not installed: ", package)
    }
  }

  # 파일은 반복문 밖에서 한 번만 읽음
  ego <- readRDS(input_files[["enrichment"]])
  map_df <- read.csv(input_files[["mapping"]], stringsAsFactors = FALSE,
                     check.names = FALSE, colClasses = "character")
  rld <- readRDS(input_files[["expression"]])
  enrichment <- ego@result
  expression <- SummarizedExperiment::assay(rld)
  if (!all(c("ID", "Description", "geneID") %in% names(enrichment))) {
    stop("Enrichment result must contain ID, Description and geneID columns.")
  }
  if (!pathway_geneid_type %in% names(map_df)) {
    stop("Mapping column not found: ", pathway_geneid_type)
  }
  # 기존 코드와 동일하게 첫 열을 발현 행렬의 원본 ID로 사용
  main_col <- names(map_df)[1]
  membership_list <- vector("list", length(pathway_ids))
  pathway_labels <- setNames(character(length(pathway_ids)), pathway_ids)

  # 각 pathway에서 기존 방식으로 geneID 추출 및 매핑
  for (i in seq_along(pathway_ids)) {
    pathway_id <- pathway_ids[i]
    pathway_row <- enrichment[which(enrichment$ID == pathway_id), , drop = FALSE]
    if (nrow(pathway_row) != 1L) {
      stop("Expected exactly one enrichment result for pathway: ", pathway_id)
    }
    ids_str <- as.character(pathway_row$geneID[1])
    if (is.na(ids_str) || !nzchar(trimws(ids_str))) {
      stop("Empty geneID list for pathway: ", pathway_id)
    }
    gene_ids <- unique(trimws(strsplit(ids_str, "/", fixed = TRUE)[[1]]))
    gene_ids <- gene_ids[nzchar(gene_ids)]
    if (!length(gene_ids)) stop("No valid gene IDs for pathway: ", pathway_id)

    target_genes_df <- map_df[
      map_df[[pathway_geneid_type]] %in% gene_ids, , drop = FALSE
    ]
    if (!nrow(target_genes_df)) stop("No mapped genes for pathway: ", pathway_id)

    # Single의 중복 ID 검증을 pathway별로 유지
    cols_to_check <- intersect(
      unique(c(main_col, "ENTREZID", "ENSEMBL", "TAIR", "SYMBOL", pathway_geneid_type)),
      names(target_genes_df)
    )
    for (column in cols_to_check) {
      values <- target_genes_df[[column]]
      values <- values[!is.na(values) & nzchar(trimws(values))]
      duplicates <- unique(values[duplicated(values)])
      if (length(duplicates)) {
        stop("Duplicate ", column, " IDs in ", pathway_id, ": ",
             paste(head(duplicates, 10), collapse = ", "))
      }
    }

    mapped_ids <- target_genes_df[[main_col]][
      match(gene_ids, target_genes_df[[pathway_geneid_type]])
    ]
    pathway_labels[pathway_id] <- paste0(pathway_row$Description[1], " [", pathway_id, "]")
    membership_list[[i]] <- data.frame(
      pathway_id = pathway_id,
      pathway_name = as.character(pathway_row$Description[1]),
      gene_id = gene_ids,
      expression_id = mapped_ids,
      stringsAsFactors = FALSE
    )
  }

  # 유전자별 Z-score는 한 번 계산한 뒤 각 pathway 그룹에 배치
  membership <- do.call(rbind, membership_list)
  membership$in_expression <- !is.na(membership$expression_id) &
    nzchar(membership$expression_id) & membership$expression_id %in% rownames(expression)
  matched <- membership[membership$in_expression, , drop = FALSE]
  missing_pathways <- setdiff(pathway_ids, matched$pathway_id)
  if (length(missing_pathways)) {
    stop("No expression data for pathways: ", paste(missing_pathways, collapse = ", "))
  }
  mat <- expression[unique(matched$expression_id), , drop = FALSE]
  if (ncol(mat) < 2L) stop("At least two samples are required for row Z-scores.")
  row_sd <- apply(mat, 1, sd)
  keep <- apply(mat, 1, function(x) all(is.finite(x))) & is.finite(row_sd) & row_sd > 0
  if (!any(keep)) stop("No genes with finite, varying expression remain.")
  if (any(!keep)) warning(sum(!keep), " genes excluded: constant or non-finite expression.")
  z_mat <- t(scale(t(mat[keep, , drop = FALSE])))
  membership$plotted <- membership$in_expression & membership$expression_id %in% rownames(z_mat)
  missing_pathways <- setdiff(pathway_ids, membership$pathway_id[membership$plotted])
  if (length(missing_pathways)) {
    stop("No genes remain after Z-score filtering for: ", paste(missing_pathways, collapse = ", "))
  }

  # 공통 유전자는 소속된 pathway마다 한 번씩 표시
  pathway_matrices <- vector("list", length(pathway_ids))
  pathway_rows <- vector("list", length(pathway_ids))
  for (i in seq_along(pathway_ids)) {
    pathway_id <- pathway_ids[i]
    gene_ids <- unique(membership$expression_id[
      membership$pathway_id == pathway_id & membership$plotted
    ])
    pathway_matrices[[i]] <- z_mat[gene_ids, , drop = FALSE]
    pathway_rows[[i]] <- data.frame(
      pathway_id = pathway_id,
      expression_id = gene_ids,
      stringsAsFactors = FALSE
    )
  }
  z_mat <- do.call(rbind, pathway_matrices)
  row_metadata <- do.call(rbind, pathway_rows)
  # 동일 유전자의 반복 행을 구분하는 내부 ID. 표시 이름은 별도 설정.
  row_metadata$row_id <- paste0("row_", seq_len(nrow(row_metadata)))
  rownames(z_mat) <- row_metadata$row_id
  group <- factor(
    unname(pathway_labels[row_metadata$pathway_id]),
    levels = unname(pathway_labels[pathway_ids])
  )

  # SYMBOL은 표시용으로만 사용하고 원본 ID는 보존
  row_labels <- row_metadata$expression_id
  if ("SYMBOL" %in% names(map_df)) {
    symbols <- map_df$SYMBOL[match(row_labels, map_df[[main_col]])]
    valid <- !is.na(symbols) & nzchar(trimws(symbols))
    row_labels[valid] <- symbols[valid]
  }
  group_colors <- setNames(grDevices::hcl.colors(nlevels(group), "Dark 3"), levels(group))
  ht <- ComplexHeatmap::Heatmap(
    z_mat, name = "Z-score",
    col = circlize::colorRamp2(c(-2, 0, 2), c("#0000FF", "#FFFFFF", "#FF0000")),
    row_split = group, row_gap = grid::unit(2, "mm"),
    left_annotation = ComplexHeatmap::rowAnnotation(
      Pathway = group, col = list(Pathway = group_colors)
    ),
    cluster_rows = FALSE, cluster_row_slices = FALSE, cluster_columns = FALSE,
    row_title = NULL, row_labels = row_labels,
    row_names_gp = grid::gpar(fontsize = 7), column_names_rot = 45,
    column_title = "Selected Pathway Genes"
  )

  output_dir <- file.path(analysis_dir, "multi_heatmap")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  # 고정 파일명: 같은 분석의 Multi 재실행 시 기존 Multi 결과를 대체
  grDevices::svg(file.path(output_dir, "multi_pathway_heatmap.svg"),
                 width = 14, height = max(8, nrow(z_mat) * 0.12))
  tryCatch(
    ComplexHeatmap::draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right"),
    finally = grDevices::dev.off()
  )
  write.csv(membership, file.path(output_dir, "pathway_gene_membership.csv"), row.names = FALSE)
  write.csv(z_mat, file.path(output_dir, "heatmap_zscore.csv"))
  row_metadata$label <- row_labels
  write.csv(row_metadata, file.path(output_dir, "heatmap_rows.csv"), row.names = FALSE)
  cat("Multi pathway heatmap saved to:", output_dir, "\n")
  invisible(list(matrix = z_mat, membership = membership,
                 rows = row_metadata, output_dir = output_dir))
}

# source()로 읽을 때는 실행하지 않음. CLI 목록은 쉼표로 구분.
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 7L) {
    stop(paste(
      "Usage: Rscript run_multi_pathway_heatmap.R",
      "<workspace> <method> <combo_name> <ontology> <database>",
      "<comma-separated-pathway_ids> <pathway_geneid_type>"
    ))
  }
  run_multi_pathway_heatmap(
    workspace = args[[1]], method = args[[2]], combo_name = args[[3]],
    ontology = args[[4]], database = args[[5]],
    pathway_ids = strsplit(args[[6]], ",", fixed = TRUE)[[1]],
    pathway_geneid_type = args[[7]]
  )
}
