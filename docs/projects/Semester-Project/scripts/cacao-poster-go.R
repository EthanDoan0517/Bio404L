# Run from the project root. Use the verified full-cohort ashr result from
# dge-wrap-up-viz.qmd, "Preparing today's lab" and "Visualizing DGE datasets with R."
library(AnnotationHub)
library(clusterProfiler)
library(dplyr)
library(tibble)
dir <- file.path("05 - Results and Figures", "Poster figures", "Supporting files")
res_df <- read.csv(file.path(dir, "Cultivated-vs-Wild-ashr-QMD.csv"))
# Visualizing DGE datasets with R, steps 9–10. This file already contains
# the original gene column produced by rownames_to_column("gene").
res_df <- res_df %>% filter(!is.na(padj))
res_df <- res_df %>% mutate(diffexpressed = case_when(
  log2FoldChange > 1 & padj < 0.05 ~ "UP",
  log2FoldChange < -1 & padj < 0.05 ~ "DOWN",
  TRUE ~ "NOT"
))
# Gene Ontology Enrichment Analyses, steps 2–7. The cacao database uses
# numeric NCBI Gene IDs as GID, with no species prefix to remove.
ah <- AnnotationHub()
query(ah, c("Theobroma cacao", "OrgDb"))
org_db <- ah[["AH121027"]]
sig_degs <- res_df %>% filter(diffexpressed != "NOT")
only_up_degs <- res_df %>% filter(diffexpressed == "UP")
only_down_degs <- res_df %>% filter(diffexpressed == "DOWN")
all_gene_names <- c(res_df$gene)
sig_deg_names <- c(sig_degs$gene)
sig_up_names <- c(only_up_degs$gene)
sig_down_names <- c(only_down_degs$gene)
# Step 7 handles NCBI-style identifiers. The optional "GeneID:" prefix is
# absent in these tables. The course string-cleaning step also ensures the
# enrichment universe is a character vector, as enrichGO requires.
clean_sig_deg_names <- unlist(lapply(sig_deg_names, function(x) gsub("GeneID:", "", x)))
clean_uni_names <- unlist(lapply(all_gene_names, function(x) gsub("GeneID:", "", x)))
clean_sig_up_names <- unlist(lapply(sig_up_names, function(x) gsub("GeneID:", "", x)))
clean_sig_down_names <- unlist(lapply(sig_down_names, function(x) gsub("GeneID:", "", x)))
# Steps 8, 10 and 11. Match the course's biological-process, BH and q cutoffs.
ego <- enrichGO(gene=clean_sig_deg_names, universe=clean_uni_names, OrgDb=org_db,
                keyType="GID", ont="BP", pAdjustMethod="BH", qvalueCutoff=0.05, readable=TRUE)
sig_up_ego <- enrichGO(gene=clean_sig_up_names, universe=clean_uni_names, OrgDb=org_db,
                keyType="GID", ont="BP", pAdjustMethod="BH", qvalueCutoff=0.05, readable=TRUE)
sig_down_ego <- enrichGO(gene=clean_sig_down_names, universe=clean_uni_names, OrgDb=org_db,
                keyType="GID", ont="BP", pAdjustMethod="BH", qvalueCutoff=0.05, readable=TRUE)
goa_summary <- data.frame(ego)
up_goa_summary <- data.frame(sig_up_ego)
down_goa_summary <- data.frame(sig_down_ego)
write.csv(goa_summary, file.path(dir, "Cacao-All-GO-BP-QMD.csv"))
write.csv(up_goa_summary, file.path(dir, "Cacao-Higher-GO-BP-QMD.csv"))
write.csv(down_goa_summary, file.path(dir, "Cacao-Lower-GO-BP-QMD.csv"))

# Gene Ontology Enrichment Analyses, step 9, displayed against the saved all-genes table.
library(enrichplot)
dotplot(ego, showCategory=50)
