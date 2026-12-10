# Follow-up to cacao-poster-correlation.R, using the same imported dds and samples.
# dge-wrap-up-viz.qmd, "Preparing today's lab", steps 1–3.
library(dplyr)
library(tibble)
library(RColorBrewer)
good_rows <- rowSums(counts(dds)) >= 10
dds <- dds[good_rows,]
dds$group <- relevel(dds$group, ref = "Wild")
dds <- DESeq(dds)
res_cacao_ashr <- lfcShrink(dds, contrast = c("group","Cultivated","Wild"), type = "ashr", alpha = 0.05)

# "Visualizing DGE datasets with R", steps 1–3 and 12.
samples$sample_name <- paste(samples$group, samples$replicate, sep = "_")
colnames(dds) <- samples$sample_name
normalized_counts <- counts(dds, normalized = TRUE) %>%
  data.frame() %>%
  rownames_to_column(var = "gene") %>%
  as_tibble()
dir <- file.path("05 - Results and Figures", "Poster figures", "Supporting files")
write.csv(normalized_counts, file.path(dir, "Cacao-normalized-counts-QMD.csv"), row.names = FALSE)
res_df <- as.data.frame(res_cacao_ashr) %>% tibble::rownames_to_column("gene")
write.csv(res_df, file.path(dir, "Cultivated-vs-Wild-ashr-QMD.csv"), row.names = FALSE)

# "Visualizing DGE datasets with R", steps 5–6. Columns 2–21 hold the 20 trees.
heat_colors <- rev(brewer.pal(6, "RdYlBu"))
