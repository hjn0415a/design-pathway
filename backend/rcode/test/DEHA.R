

workspace  <- "C:\\Users\\qlcsk\\Desktop\\Designpathway\\design-pathway/backend\\users\\aafa9a7a-1db7-11f1-ac3d-0242ac120002"
method <- "wald_ppsag_Con"
org_db       <- "Ppatens"
showCategory <- 10
p_cut        <- 0.05
width        <- 8
height       <- 8



library(tidyverse)
library(GO.db)
library(dplyr)
library(clusterProfiler)

method_path <- file.path(workspace, "csv-files/output", method)
csv_path <- read.csv(file.path(method_path,"deg\\FC70_p0.01","filtered_gene_list.csv"))

database<-read.csv("C:\\Users\\qlcsk\\Desktop\\Designpathway/Ppatens_annotation_info.csv",header=TRUE)
database_GO <- database[database$GO !="",]

#추후 체크 한번 더더
df_latest <- database_GO %>%
  mutate(base_id = str_remove(transcriptName, "V[0-9.]+$")) %>% # 앞부분 ID 추출
  group_by(base_id) %>%
  slice_max(order_by = transcriptName, n = 1) %>% # 문자열 정렬상 가장 큰 값(최신) 선택
  ungroup()




raw_data <- data.frame(
gene_id = df_latest$locusName,
go_id = df_latest$GO)


Pp_term2gene <- raw_data %>%
  separate_rows(go_id, sep = " ") %>%
  dplyr::select(go_id, gene_id)


go_info <- AnnotationDbi::select(GO.db, 
                                 keys = keys(GO.db), 
                                 columns = c("ONTOLOGY", "TERM"))
colnames(go_info) <- c("go_id", "ontology", "name")
my_full_data <- Pp_term2gene %>%
  inner_join(go_info, by = "go_id")

bp_t2g <- my_full_data %>% filter(ontology == "BP") %>% dplyr::select(go_id, gene_id)
bp_t2n <- my_full_data %>% filter(ontology == "BP") %>% dplyr::select(go_id, name)





ego <- enricher(gene=csv_path$GENE, TERM2GENE = bp_t2g, TERM2NAME = bp_t2n,pvalueCutoff = 0.9, qvalueCutoff = 1)



p <-dotplot(ego, showCategory = showCategory, x = "GeneRatio", color = "p.adjust")


p



