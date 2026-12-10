# BIOL 404L cacao poster. AI-assisted adaptation of Ethan's completed class notebooks.
# diff-gene-expression.qmd: Preparing the Meta-Data Table; Putting Everything Together;
# Quality Checking BEFORE DGE!; Running the DGE Analysis!; Assessing DGE Results.
# dge-wrap-up-viz.qmd: Visualizing DGE datasets with R (plots and exported tables).
# The completed notebooks' scripts/dge_base_analysis.R supplies plotPCA(returnData=TRUE),
# input alignment, plot export and sessionInfo. Only the full 20-sample cohort is fitted.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 3L) stop("Usage: Rscript cacao-figures.R <qc|pca|compare|qmd> <project-root> <output-folder>")
mode <- match.arg(args[1], c("qc","pca","compare","qmd"))
root <- normalizePath(args[2], mustWork=TRUE)
out <- args[3]
dir.create(out, recursive=TRUE, showWarnings=FALSE)
src <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])))
suppressPackageStartupMessages({library(DESeq2); library(tximport); library(ggplot2)})
samples <- read.csv(file.path(src,"samples.csv"), stringsAsFactors=FALSE)
stopifnot(nrow(samples)==20, !anyDuplicated(samples$sample_id),
          all(table(factor(samples$group,levels=c("Wild","Cultivated")))==10),
          all(samples$expected_pairs>0))
samples$group <- factor(samples$group, levels=c("Wild","Cultivated"))
rownames(samples) <- samples$sample_id
path <- function(id, ...) file.path(root,"quant",id,...)
files <- setNames(path(samples$sample_id,"quant.sf"),samples$sample_id)
qc <- samples[,c("sample_id","group","expected_pairs")]
qc$complete <- file.exists(path(qc$sample_id,"GUIDED_COMPLETE")) & file.exists(files)
qc$before_pairs <- qc$after_pairs <- qc$salmon_pairs <- qc$mapped_pct <- NA_real_
qc$index_hash <- NA_character_
for (i in which(qc$complete)) {
    id <- qc$sample_id[i]
    fp <- jsonlite::fromJSON(path(id,"fastp.json"))
    sm <- jsonlite::fromJSON(path(id,"aux_info","meta_info.json"))
    qc$before_pairs[i] <- fp$summary$before_filtering$total_reads/2
    qc$after_pairs[i] <- fp$summary$after_filtering$total_reads/2
    qc$salmon_pairs[i] <- sm$num_processed
    qc$mapped_pct[i] <- sm$percent_mapped
    if (!is.null(sm$index_seq_hash)) qc$index_hash[i] <- sm$index_seq_hash
}
qc$retained_pct <- 100*qc$after_pairs/qc$before_pairs
write.csv(qc,file.path(out,"sample-QC.csv"),row.names=FALSE)
print(qc[,c("sample_id","group","complete","retained_pct","mapped_pct")],row.names=FALSE)
if(mode=="qc") quit(status=0)
if(!all(qc$complete)) stop("Waiting for all 20 verified full samples. See sample-QC.csv.")
stopifnot(!anyNA(qc[,c("before_pairs","after_pairs","salmon_pairs","mapped_pct")]),
          all(qc$before_pairs==qc$expected_pairs),all(qc$after_pairs>0),
          all(qc$after_pairs<=qc$before_pairs),all(qc$salmon_pairs==qc$after_pairs),
          all(is.finite(qc$mapped_pct)),all(qc$mapped_pct>0 & qc$mapped_pct<=100))
if(length(unique(na.omit(qc$index_hash)))>1L) stop("Multiple Salmon index hashes. Check reference provenance.")
if(!file.exists(file.path(root,"logs","guided_reference_verified.txt"))) stop("Run the transcript identity check before fitting.")
ref <- read.delim(file.path(src,"reference-map.tsv"),colClasses=c("character","character","integer","character"))
stopifnot(!anyDuplicated(ref$transcript_id),!anyNA(ref))
indexed_lengths <- setNames(ref$reference_length,ref$transcript_id)
# The archived Salmon index uses default terminal poly-A clipping. This checks its
# reported target lengths without modifying quant.sf, the reads or the gene map.
clipped <- read.delim(file.path(out,"Salmon-index-lengths.tsv"),stringsAsFactors=FALSE)
stopifnot(!anyDuplicated(clipped$transcript_id),all(clipped$transcript_id %in% ref$transcript_id),
          all(indexed_lengths[clipped$transcript_id]==clipped$fasta_length),
          all(clipped$terminal_A_count>=10),all(clipped$expected_index_length>0),
          all(clipped$fasta_length-clipped$terminal_A_count==clipped$expected_index_length))
indexed_lengths[clipped$transcript_id] <- clipped$expected_index_length
first_ids <- NULL
for (p in files) {
    z <- read.delim(p, stringsAsFactors=FALSE)
    stopifnot(all(c("Name","Length","TPM","NumReads") %in% names(z)),
              !anyDuplicated(z$Name), length(z$Name)==nrow(ref),
              setequal(z$Name,ref$transcript_id),
              all(is.finite(z$NumReads)),all(z$NumReads>=0),sum(z$NumReads)>0)
    wrong <- which(is.na(z$Length) | z$Length!=indexed_lengths[z$Name])
    if(length(wrong)) {
        j <- head(wrong,10L)
        print(data.frame(id=z$Name[j],fasta=ref$reference_length[match(z$Name[j],ref$transcript_id)],
                         expected_index=indexed_lengths[z$Name[j]],reported=z$Length[j]),row.names=FALSE)
        stop(length(wrong)," target lengths differ from the verified index prediction in ",p)
    }
    if(is.null(first_ids)) first_ids <- z$Name else stopifnot(identical(z$Name,first_ids))
}
cat("All 20 Salmon tables match the transcript IDs and predicted indexed lengths.\n")
txi <- tximport(files, type="salmon", tx2gene=ref[,c("transcript_id","gene_id")])
stopifnot(identical(colnames(txi$counts),rownames(samples)))
dds <- DESeqDataSetFromTximport(txi,colData=samples,design=~group)
if (mode=="qmd") {
    source(file.path(src,"cacao-guided-chunks.R"),local=TRUE)
    quit(status=0)
}
save_plot <- function(plot,stem) {
    ggsave(file.path(out,paste0(stem,".pdf")),plot=plot,width=8.4,height=5.6,bg="white")
    ggsave(file.path(out,paste0(stem,".png")),plot=plot,width=8.4,height=5.6,dpi=320,bg="white")
}
theme_set(theme_bw(base_size=15))
if(mode=="pca") {
    rld <- rlog(dds,blind=TRUE)
    pcs <- plotPCA(rld,intgroup="group",returnData=TRUE)
    vari <- 100*attr(pcs,"percentVar")
    pcs$sample_id <- rownames(pcs)
    pcs$cultivation <- samples[pcs$sample_id,"group"]
    stopifnot(nrow(pcs)==20,!anyNA(pcs$cultivation))
    write.csv(pcs[,c("sample_id","cultivation","PC1","PC2")],file.path(out,"PCA-coordinates.csv"),row.names=FALSE)
    write.csv(data.frame(axis=c("PC1","PC2"),percent_variance=vari),file.path(out,"PCA-variance.csv"),row.names=FALSE)
    g <- ggplot(pcs,aes(PC1,PC2,color=cultivation,shape=cultivation))+
        geom_point(size=3.8,alpha=.9)+
        scale_color_manual(values=c(Wild="#146958",Cultivated="#AD4E24"))+
        scale_shape_manual(values=c(Wild=16,Cultivated=17))+
        labs(x=sprintf("PC1 (%.1f%% of variance)",vari[1]),y=sprintf("PC2 (%.1f%% of variance)",vari[2]),color="Cacao group",shape="Cacao group")+
        theme(panel.grid.minor=element_blank(),legend.position="bottom")
    save_plot(g,"01-Cacao-expression-PCA")
    cat("PCA ready: review sample-QC.csv and the PCA before starting the comparison.\n")
}
if(mode=="compare") {
    if(length(args)<4 || args[4]!="cultivated-vs-wild-reviewed") stop("Confirm contrast and inspect sample QC/PCA first.")
    if(!file.exists(file.path(out,"01-Cacao-expression-PCA.pdf"))) stop("The full-cohort PCA is pending.")
    dds <- dds[rowSums(counts(dds))>=10,]
    dds <- DESeq(dds)
    raw <- results(dds,contrast=c("group","Cultivated","Wild"),alpha=0.05)
    coefficient <- "group_Cultivated_vs_Wild"
    stopifnot(coefficient %in% resultsNames(dds))
    shr <- lfcShrink(dds,coef=coefficient,res=raw,type="apeglm")
    res <- as.data.frame(shr)
    res$gene_id <- rownames(res)
    res$log2FoldChange_unshrunken <- raw$log2FoldChange
    res$pvalue <- raw$pvalue
    res$padj <- raw$padj
    res <- res[,c("gene_id","baseMean","log2FoldChange","lfcSE","log2FoldChange_unshrunken","pvalue","padj")]
    write.csv(res,file.path(out,"Cultivated-vs-Wild-DESeq2.csv"),row.names=FALSE,na="NA")
    # diff-gene-expression.qmd, "Assessing DGE Results": plot the shrunken DESeq2 result.
    draw_ma <- function() {
        par(mfrow=c(1,2), mar=c(5,5,4,1))
        plotMA(raw, alpha=0.05, ylim=c(-2,2), main="Cultivated / wild: unshrunken")
        plotMA(shr, alpha=0.05, ylim=c(-2,2), main="Cultivated / wild: apeglm")
    }
    pdf(file.path(out,"02-Cultivated-vs-Wild-MA.pdf"), width=11, height=5.6)
    draw_ma()
    dev.off()
    png(file.path(out,"02-Cultivated-vs-Wild-MA.png"), width=11, height=5.6, units="in", res=320)
    draw_ma()
    dev.off()
    n_sig <- sum(res$padj<.05,na.rm=TRUE)
    write.csv(data.frame(genes_after_count_filter=nrow(res),genes_with_adjusted_p=sum(!is.na(res$padj)),
              adjusted_p_below_0.05=n_sig),file.path(out,"DE-summary.csv"),row.names=FALSE)
    cat("MA figure and full results table ready. Positive effects indicate higher expression in cultivated cacao.\n")
}
writeLines(capture.output(sessionInfo()),file.path(out,"R-session.txt"))

