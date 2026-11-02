# AI-adapted code: Codex, November 2, 2026. Based on the saved October 19 script.
# The saved October 19 fit was reused on November 2; this rebuild is optional.
# BIOL 404/504: Drosophila differential gene expression
# Run with Source in RStudio. Uses existing local inputs; no package installs.
# Positive Maine fold change means higher expression at 29C relative to 21C.
set.seed(404)
analysis_dir <- Sys.getenv("DROSOPHILA_DATA_DIR", unset=file.path(Sys.getenv("USERPROFILE"), "Desktop", "bioinformatics", "Guided_DGE_Analysis"))
mapping_file <- Sys.getenv("DROSOPHILA_MAPPING_FILE", unset=file.path(Sys.getenv("USERPROFILE"), "Desktop", "bioinformatics", "Guided_DGE_Data", "Guided_DGE_Data", "tx2gene.csv"))
output_dir <- Sys.getenv("DROSOPHILA_BASE_RESULTS", unset=file.path(analysis_dir, "results", "base-fit"))
if(file.exists(file.path(output_dir,"RUN_COMPLETE.txt")))
  stop("A completed base analysis already exists here. Preserve it and choose a new DROSOPHILA_BASE_RESULTS directory to rebuild.")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
run_lab <- function() {
  log_connection <- file(file.path(output_dir, "analysis_log.txt"), "wt")
  sink(log_connection, split = TRUE)
  on.exit({sink(); close(log_connection)}, add = TRUE)
  cat("BIOL 404/504 DGE analysis\nMeeting: October 19, 2026\nRun time:", format(Sys.time()), "\n")
  suppressPackageStartupMessages({library(tximport); library(DESeq2); library(apeglm); library(pheatmap); library(ggplot2)})
  packages <- c("tximport", "DESeq2", "apeglm", "pheatmap", "ggplot2")
  stopifnot(all(vapply(packages, requireNamespace, logical(1), quietly = TRUE)))
  samples <- read.csv(file.path(analysis_dir, "metadata", "DGE.Drosophila.Metadata.csv"))
  samples[] <- lapply(samples, function(x) if(is.character(x)) trimws(x) else x)
  samples$sample_id <- with(samples, paste(Geographic.Location, Temperature, paste0("R", Replicate), sep = "_"))
  samples$quant_folder <- with(samples, sprintf("Dmel_%s_%s_Rep%s_Quant", Geographic.Location, Temperature, Replicate))
  samples$group <- factor(with(samples, paste(Geographic.Location, Temperature, sep = "_")), levels=c("Maine_21C", "Maine_29C", "Panama_21C", "Panama_29C"))
  rownames(samples) <- samples$sample_id
  stopifnot(nrow(samples) == 12L, !anyDuplicated(samples$sample_id), all(table(samples$group)==3L))
  quant_files <- setNames(file.path(analysis_dir, "quant_data", samples$quant_folder, "quant.sf"), samples$sample_id)
  stopifnot(all(file.exists(quant_files)))
  tx2gene <- read.csv(mapping_file)
  stopifnot(identical(names(tx2gene), c("TXNAME", "GENEID")), !anyDuplicated(tx2gene$TXNAME), !anyNA(tx2gene))
  quant_data <- lapply(quant_files, read.delim)
  reference_names <- quant_data[[1]]$Name
  for (x in quant_data) {
    stopifnot(identical(names(x), c("Name", "Length", "EffectiveLength", "TPM", "NumReads")),
              identical(x$Name, reference_names), !anyDuplicated(x$Name),
              all(is.finite(x$NumReads)), all(x$NumReads >= 0),
              all(is.finite(x$TPM)), all(x$TPM >= 0), abs(sum(x$TPM)-1e6)<10)
  }
  mapped <- reference_names %in% tx2gene$TXNAME
  sample_qc <- data.frame(sample_id=samples$sample_id, group=samples$group,
    transcripts=vapply(quant_data,nrow,integer(1)),
    total_estimated_reads=vapply(quant_data,function(x)sum(x$NumReads),numeric(1)),
    unmapped_transcripts=sum(!mapped),
    unmapped_estimated_reads=vapply(quant_data,function(x)sum(x$NumReads[!mapped]),numeric(1)))
  sample_qc$unmapped_read_percent <- 100*sample_qc$unmapped_estimated_reads/sample_qc$total_estimated_reads
  write.csv(sample_qc,file.path(output_dir,"sample_QC.csv"),row.names=FALSE)
  write.csv(samples,file.path(output_dir,"metadata_used.csv"),row.names=FALSE)
  write.csv(tx2gene,file.path(output_dir,"tx2gene_used.csv"),row.names=FALSE)
  write.csv(data.frame(transcript=reference_names[!mapped]),file.path(output_dir,"unmapped_transcripts.csv"),row.names=FALSE)
  input_files <- c(quant_files, metadata=file.path(analysis_dir,"metadata","DGE.Drosophila.Metadata.csv"), mapping=mapping_file)
  write.csv(data.frame(file=unname(input_files),md5=unname(tools::md5sum(input_files))),file.path(output_dir,"input_checksums.csv"),row.names=FALSE)
  cat("\nAll 12 inputs passed structural checks. Transcript mapping:",sum(mapped),"of",length(mapped),"\n")
  print(sample_qc)
  txi <- tximport(quant_files, type="salmon", tx2gene=tx2gene)
  stopifnot(identical(colnames(txi$counts),rownames(samples)))
  dds <- DESeqDataSetFromTximport(txi, colData=samples, design=~group)
  input_gene_count <- nrow(dds)
  cat("\nComputing rlog for the lab's quality-control plots...\n")
  rld <- rlog(dds, blind=TRUE)
  rld_corr <- cor(assay(rld))
  write.csv(rld_corr,file.path(output_dir,"sample_correlations.csv"))
  pca_data <- plotPCA(rld,intgroup=c("Temperature","Geographic.Location"),returnData=TRUE)
  percent_var <- round(100*attr(pca_data,"percentVar"),1)
  write.csv(pca_data,file.path(output_dir,"PCA_coordinates.csv"),row.names=FALSE)
  theme_set(theme_bw(base_size=12))
  pca_plot <- ggplot(pca_data,aes(PC1,PC2,color=Temperature,shape=Geographic.Location))+
    geom_point(size=4)+geom_text(aes(label=name),size=2.4,vjust=-0.8,show.legend=FALSE)+
    xlab(paste0("PC1: ",percent_var[1],"% variance"))+ylab(paste0("PC2: ",percent_var[2],"% variance"))+
    ggtitle("Drosophila samples: temperature and geography")+coord_cartesian(clip="off")+
    theme(plot.margin=margin(15,30,15,30))
  ggsave(file.path(output_dir,"PCA_temperature_geography.png"),pca_plot,width=10,height=7,dpi=180)
  for(variable in c("Temperature","Geographic.Location")) {
    p <- plotPCA(rld,intgroup=variable)+ggtitle(paste("PCA by",gsub("\\."," ",variable)))+theme_bw(base_size=12)
    ggsave(file.path(output_dir,paste0("PCA_",variable,".png")),p,width=8,height=6,dpi=180)
  }
  meta <- samples[,c("Temperature","Geographic.Location"),drop=FALSE]
  pheatmap(rld_corr,annotation_col=meta,annotation_row=meta,
    main="Sample correlations (rlog counts)",fontsize=9,
    filename=file.path(output_dir,"sample_correlation_heatmap.png"),width=11,height=9)
  good_rows <- rowSums(counts(dds))>=10
  dds <- dds[good_rows,]
  cat("\nGene filter:",input_gene_count,"imported;",nrow(dds),"retained (sum of counts >=10).\n")
  dds <- DESeq(dds, parallel=FALSE)
  cat("\nFitted coefficients:\n"); print(resultsNames(dds))
  contrasts <- list(Maine_29C_vs_21C=c("Maine_29C","Maine_21C"),
    Panama_29C_vs_21C=c("Panama_29C","Panama_21C"),
    Panama_vs_Maine_21C=c("Panama_21C","Maine_21C"),
    Panama_vs_Maine_29C=c("Panama_29C","Maine_29C"))
  results_list <- list()
  contrast_summary <- data.frame()
  for(nm in names(contrasts)) {
    pair <- contrasts[[nm]]
    res <- results(dds,contrast=c("group",pair),alpha=0.05)
    results_list[[nm]] <- res
    tab <- data.frame(gene_id=rownames(res),as.data.frame(res),row.names=NULL)
    tab <- tab[order(tab$padj,na.last=TRUE),]
    write.csv(tab,file.path(output_dir,paste0(nm,"_DEG.csv")),row.names=FALSE)
    sig <- !is.na(res$padj) & res$padj<0.05
    contrast_summary <- rbind(contrast_summary,data.frame(comparison=nm,numerator=pair[1],reference=pair[2],
      genes_tested=sum(!is.na(res$pvalue)),genes_with_adjusted_p=sum(!is.na(res$padj)),
      FDR_below_0.05=sum(sig),higher_in_numerator=sum(sig & res$log2FoldChange>0),
      lower_in_numerator=sum(sig & res$log2FoldChange<0)))
    cat("\n",nm,"\n"); print(summary(res))
  }
  res_maine_21C_29C <- results_list$Maine_29C_vs_21C
  res_maine_21_29_apeglm <- lfcShrink(dds,coef="group_Maine_29C_vs_Maine_21C",type="apeglm",res=res_maine_21C_29C)
  shrunk <- data.frame(gene_id=rownames(res_maine_21_29_apeglm),as.data.frame(res_maine_21_29_apeglm),row.names=NULL)
  shrunk <- shrunk[order(shrunk$padj,na.last=TRUE),]
  write.csv(shrunk,file.path(output_dir,"Maine.21C_29C.DEG.csv"),row.names=FALSE)
  write.csv(contrast_summary,file.path(output_dir,"contrast_summary.csv"),row.names=FALSE)
  write.csv(data.frame(gene_id=rownames(dds),counts(dds,normalized=TRUE),check.names=FALSE),file.path(output_dir,"normalized_gene_counts.csv"),row.names=FALSE)
  png(file.path(output_dir,"Maine_MA_raw_vs_shrunken.png"),width=1800,height=850,res=160)
  par(mfrow=c(1,2),mar=c(5,5,4,1))
  plotMA(res_maine_21C_29C,alpha=0.05,ylim=c(-2,2),main="Maine 29C / 21C: unshrunken")
  plotMA(res_maine_21_29_apeglm,alpha=0.05,ylim=c(-2,2),main="Maine 29C / 21C: apeglm")
  dev.off()
  saveRDS(dds,file.path(output_dir,"dds_fitted.rds"))
  saveRDS(rld,file.path(output_dir,"rlog_QC.rds"))
  save(samples,tx2gene,quant_files,txi,dds,rld,rld_corr,meta,pca_data,pca_plot,
    res_maine_21C_29C,res_maine_21_29_apeglm,results_list,contrast_summary,sample_qc,
    file=file.path(output_dir,"lab_meeting_workspace.RData"))
  capture.output(sessionInfo(),file=file.path(output_dir,"sessionInfo.txt"))
  range_corr <- range(rld_corr[upper.tri(rld_corr)])
  html_table <- function(df) paste0("<table><thead><tr>",paste0("<th>",names(df),"</th>",collapse=""),"</tr></thead><tbody>",
    paste(apply(df,1,function(row)paste0("<tr>",paste0("<td>",row,"</td>",collapse=""),"</tr>")),collapse=""),"</tbody></table>")
  meeting_table <- contrast_summary[,c("comparison","FDR_below_0.05","higher_in_numerator","lower_in_numerator")]
  meeting_table$comparison <- c("Maine: 29C vs 21C", "Panama: 29C vs 21C", "21C: Panama vs Maine", "29C: Panama vs Maine")
  names(meeting_table) <- c("Comparison", "Significant genes", "Higher in first group", "Lower in first group")
  brief <- paste0('<!doctype html><html lang="en"><meta charset="utf-8"><title>BIOL 404/504 | Lab meeting, October 19</title>',
    '<style>body{font:17px/1.5 system-ui;margin:40px auto;padding:0 25px;max-width:1100px;color:#172b36;background:#fafbfc}h1{font-size:36px}h2{margin-top:40px}img{max-width:100%;background:white}table{border-collapse:collapse;width:100%;font-size:14px;background:white}td,th{border-bottom:1px solid #d6dfe5;padding:9px;text-align:left}th{background:#e8f1f6}.lead{font-size:21px}.note{border-left:4px solid #d6a442;padding:10px 18px;background:#fff9eb}a{color:#126180}</style>',
    '<h1>BIOL 404/504 lab meeting</h1><p class="lead">October 19, 2026 · Drosophila differential gene expression</p>',
    '<p>Completed the locally saved Differential Gene Expression lab handout through result export. All 12 Salmon files were validated; 3 replicates per temperature/location group. Original inputs and the old October 5 script were preserved.</p>',
    '<h2>Ready to discuss</h2><ul><li>',input_gene_count,' genes imported; ',nrow(dds),' retained after filtering for at least 10 counts across all samples.</li>',
    '<li>PCA: PC1 ',percent_var[1],'%; PC2 ',percent_var[2],'% (',sum(percent_var),'% combined).</li>',
    '<li>Pairwise rlog sample correlations range from ',sprintf('%.4f',range_corr[1]),' to ',sprintf('%.4f',range_corr[2]),'. Review the PCA and clustering below; no samples were removed.</li>',
    '<li>Maine comparison: positive log2 fold change means higher expression at 29C relative to 21C.</li></ul>',
    '<h2>Differential expression summary</h2>',html_table(meeting_table),
    '<p>Significance: Benjamini–Hochberg adjusted p &lt; 0.05, with independent filtering at alpha = 0.05. No fold-change threshold was imposed. Maine results also include apeglm fold-change shrinkage; shrinkage changes effect estimates, not the reported adjusted p values. The four contrasts are separate tests within the course group design (~ group); these do not constitute a formal interaction test.</p>',
    '<h2>Sample overview</h2><img alt="PCA with sample labels and temperature/location groups" src="PCA_temperature_geography.png">',
    '<h2>Sample correlation heatmap</h2><img alt="Sample correlation heatmap" src="sample_correlation_heatmap.png">',
    '<h2>Maine MA plots</h2><img alt="Maine MA plots before and after fold-change shrinkage" src="Maine_MA_raw_vs_shrunken.png">',
    '<h2>Input checks and limits</h2><p>',sum(mapped),' of ',length(mapped),' quantified transcript IDs matched the saved transcript-to-gene table. The ',sum(!mapped),' unmatched IDs were omitted by tximport. Their estimated-read share is ',
    sprintf('%.5f',min(sample_qc$unmapped_read_percent)),'–',sprintf('%.5f',max(sample_qc$unmapped_read_percent)),'% across samples. See sample_QC.csv and unmapped_transcripts.csv.</p>',
    '<p class="note">Scope: verified against the local DGE handout dated October 5. Today’s Blackboard agenda was not accessible, so additional requirements posted there remain unverified. Existing Salmon outputs were used; raw-read trimming and quantification were not rerun.</p>',
    '<h2>Files for the meeting</h2><ul><li><a href="Maine.21C_29C.DEG.csv">Maine results with apeglm fold changes</a></li>',
    '<li><a href="contrast_summary.csv">Summary of all four comparisons</a></li><li><a href="metadata_used.csv">Sample metadata used</a></li>',
    '<li><a href="sample_QC.csv">Input quality checks</a></li><li><a href="run_analysis.R">Complete rerunnable R analysis</a></li>',
    '<li>lab_meeting_workspace.RData: fitted analysis and plots ready to load in RStudio.</li><li>sessionInfo.txt, input_checksums.csv, analysis_log.txt: reproducibility records.</li></ul>',
    '<p>Methods reference: <a href="https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html">DESeq2 official workflow</a>.</p></html>')
  writeLines(brief,file.path(output_dir,"meeting_brief.html"))
  expected <- c("Maine.21C_29C.DEG.csv","contrast_summary.csv","PCA_temperature_geography.png",
    "sample_correlation_heatmap.png","Maine_MA_raw_vs_shrunken.png","lab_meeting_workspace.RData","meeting_brief.html")
  stopifnot(all(file.exists(file.path(output_dir,expected))),all(file.info(file.path(output_dir,expected))$size>0))
  cat("\nCOMPLETE: all expected outputs exist.\n"); print(contrast_summary)
  writeLines(paste("Completed",format(Sys.time())),file.path(output_dir,"RUN_COMPLETE.txt"))
  invisible(file.path(output_dir,"lab_meeting_workspace.RData"))
}
workspace_file <- run_lab()
load(workspace_file, envir=.GlobalEnv)
print(pca_plot)
cat("\nMeeting brief:",file.path(output_dir,"meeting_brief.html"),"\n")
