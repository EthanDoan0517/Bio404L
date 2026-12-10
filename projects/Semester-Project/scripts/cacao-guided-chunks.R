# The caller supplies dds from the verified 20-sample tximport object and out
# as the export directory. This branch starts in a fresh R session without a
# custom ggplot theme, factor palette, point labels or graphics parameters.
#
# diff-gene-expression.qmd, Quality Checking BEFORE DGE!, steps 2 and 3
# (lines 400 and 409). The cacao grouping column is named group.
rld = rlog(dds, blind = TRUE)
cacao_pca <- plotPCA(rld, intgroup = 'group')
ggsave(file.path(out,"01-Cacao-PCA-QMD.png"),plot=cacao_pca,width=10,height=7,dpi=320)
ggsave(file.path(out,"01-Cacao-PCA-QMD.pdf"),plot=cacao_pca,width=10,height=7)

# Numerical check of the displayed plot, saved separately from the drawing.
coords <- plotPCA(rld,intgroup="group",returnData=TRUE)
write.csv(data.frame(sample_id=rownames(coords),cultivation=samples[rownames(coords),"group"],
                     PC1=coords$PC1,PC2=coords$PC2),file.path(out,"QMD-PCA-coordinates.csv"),row.names=FALSE)
write.csv(data.frame(axis=c("PC1","PC2"),percent_variance=100*attr(coords,"percentVar")),
          file.path(out,"QMD-PCA-variance.csv"),row.names=FALSE)

# Running the DGE Analysis!, steps 1-2 (489-495).
good_rows <- rowSums(counts(dds)) >= 10
dds <- dds[good_rows,]
dds <- DESeq(dds)

# Assessing DGE Results, steps 3-4 (528, 536).
res_cultivated_wild <- results(dds, contrast = c("group","Cultivated","Wild"), alpha = 0.05)
res_cultivated_wild_apeglm <- lfcShrink(dds, coef = "group_Cultivated_vs_Wild",
                                       type = 'apeglm', res = res_cultivated_wild)

# Assessing DGE Results, step 5 (547 and 556). Each function contains the
# corresponding notebook call with only the result object's name changed.
raw_ma <- function() plotMA(res_cultivated_wild, ylim=c(-2,2))
shrunk_ma <- function() plotMA(res_cultivated_wild_apeglm, ylim=c(-2,2))
export_ma <- function(draw, stem) {
    # One half of the embedded 1800 x 850 reference, at double its original dpi.
    png(file.path(out,paste0(stem,".png")),width=1800,height=1700,res=320)
    draw()
    dev.off()
    pdf(file.path(out,paste0(stem,".pdf")),width=5.625,height=5.3125)
    draw()
    dev.off()
}
export_ma(raw_ma,"02a-Cacao-MA-unshrunken-QMD")
export_ma(shrunk_ma,"02b-Cacao-MA-apeglm-QMD")
tab <- as.data.frame(res_cultivated_wild_apeglm)
tab$gene_id <- rownames(tab)
tab$log2FoldChange_unshrunken <- res_cultivated_wild$log2FoldChange
tab$pvalue <- res_cultivated_wild$pvalue
tab$padj <- res_cultivated_wild$padj
write.csv(tab,file.path(out,"Cultivated-vs-Wild-DESeq2-QMD.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"QMD-R-session.txt"))
