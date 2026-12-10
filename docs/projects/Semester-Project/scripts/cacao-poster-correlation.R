# Full-sample correlation heatmap. Run from the Chocolate Project directory.
# Inputs are the verified cacao transcript map and the 20 full Salmon tables.
library(tximport)
library(DESeq2)
library(pheatmap)

# diff-gene-expression.qmd, "Putting Everything Together", steps 2–8.
dir <- "03 - Data and Sample Info"
samples <- read.csv(file.path("04 - Analysis Scripts", "cacao_guided", "samples.csv"))
rownames(samples) <- samples$sample_id
samples$group <- factor(samples$group)
quant_files <- setNames(file.path(dir, "quant", samples$sample_id, "quant.sf"), samples$sample_id)
# The first two columns of the project map are transcript_id and gene_id.
tx2gene <- read.csv(file.path("04 - Analysis Scripts", "cacao_guided", "reference-map.tsv"), sep = "\t")
txi <- tximport(quant_files, type = "salmon", tx2gene = tx2gene[1:2])
dds <- DESeqDataSetFromTximport(txi, colData = samples, design = ~ group)

# diff-gene-expression.qmd, "Quality Checking BEFORE DGE!", steps 2 and 6–8.
rld <- rlog(dds, blind = TRUE)
meta <- data.frame(Cultivation = samples$group, row.names = colnames(txi$counts))
rld_mat <- assay(rld)
rld_corr <- cor(rld_mat)

# Save the numerical source and display the instructor's step 8 figure.
# The PNG and PDF can be saved from the plot window, as in the DGE follow-up
# notebook's "Visualizing DGE datasets with R", step 7.
dir <- file.path("05 - Results and Figures", "Poster figures", "Supporting files")
write.csv(rld_corr, file.path(dir, "Cacao-sample-correlations.csv"))
pheatmap(rld_corr, annotation = meta)
