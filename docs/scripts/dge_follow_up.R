# AI-generated code: Codex, November 2, 2026. Entire script generated with AI.
# Extends the verified October 19 fit. Original inputs and outputs are preserved.
# Source from the notebook project root in RStudio (R 4.4.2).
run_dge_follow_up <- function() {
  set.seed(404)
  suppressPackageStartupMessages({
    library(DESeq2); library(ashr); library(ggplot2); library(pheatmap)
    library(clusterProfiler); library(org.Dm.eg.db); library(enrichplot)
  })
  old <- Sys.getenv("DROSOPHILA_BASE_RESULTS", unset=file.path(path.expand("~/Codex/2026-10-19/go-x20/outputs/BIOL404_lab_2026-10-19")))
  # R's Documents home differs from shell's USERPROFILE on Windows.
  if (!dir.exists(old) && !nzchar(Sys.getenv("DROSOPHILA_BASE_RESULTS"))) old <- file.path(Sys.getenv("USERPROFILE"), "Documents", "Codex",
                                        "2026-10-19/go-x20/outputs/BIOL404_lab_2026-10-19")
  if(!dir.exists(old)) stop("Set DROSOPHILA_BASE_RESULTS to the verified base-fit folder, or run scripts/dge_base_analysis.R first.")
  out <- file.path("results", "drosophila-2026-11-02")
  dir.create(out, recursive=TRUE, showWarnings=FALSE)
  local_out <- file.path(Sys.getenv("USERPROFILE"), "Desktop", "bioinformatics",
                         "Guided_DGE_Analysis", "results", "2026-11-02")
  dir.create(local_out, recursive=TRUE, showWarnings=FALSE)
  provenance <- read.csv(file.path(old, "input_checksums.csv"))
  stopifnot(all(file.exists(provenance$file)),
            identical(unname(tools::md5sum(provenance$file)), provenance$md5))
  dds <- readRDS(file.path(old, "dds_fitted.rds"))
  rld <- readRDS(file.path(old, "rlog_QC.rds"))
  stopifnot(ncol(dds)==12L, nrow(dds)==13358L,
            identical(colnames(dds), colnames(rld)),
            identical(all.vars(design(dds)), "group"))
  samples <- as.data.frame(colData(dds))
  stopifnot(all(table(samples$group)==3L), levels(dds$group)[1]=="Maine_21C")
  write.csv(provenance, file.path(out,"verified_input_checksums.csv"), row.names=FALSE)
  file.copy(file.path(old,"sample_QC.csv"), file.path(out,"sample_QC.csv"), overwrite=TRUE)
  file.copy(file.path(old,"unmapped_transcripts.csv"), file.path(out,"unmapped_transcripts.csv"), overwrite=TRUE)
  file.copy(file.path(old,"PCA_temperature_geography.png"), file.path(out,"PCA_temperature_geography.png"), overwrite=TRUE)
  file.copy(file.path(old,"sample_correlation_heatmap.png"), file.path(out,"sample_correlation_heatmap.png"), overwrite=TRUE)
  pairs <- list(Maine_29C_vs_21C=c("Maine_29C","Maine_21C"),
                Panama_29C_vs_21C=c("Panama_29C","Panama_21C"),
                Panama_vs_Maine_21C=c("Panama_21C","Maine_21C"),
                Panama_vs_Maine_29C=c("Panama_29C","Maine_29C"))
  shrunk <- list()
  comparison_summary <- data.frame()
  for (nm in names(pairs)) {
    raw <- results(dds, contrast=c("group",pairs[[nm]]), alpha=0.05)
    shrunk[[nm]] <- lfcShrink(dds, res=raw, type="ashr")
    stopifnot(identical(raw$padj, shrunk[[nm]]$padj))
    tab <- data.frame(gene=rownames(raw), as.data.frame(shrunk[[nm]]), row.names=NULL)
    tab$diffexpressed <- ifelse(!is.na(tab$padj) & tab$padj<0.05 & tab$log2FoldChange>1,"UP",
                               ifelse(!is.na(tab$padj) & tab$padj<0.05 & tab$log2FoldChange< -1,"DOWN","NOT"))
    tab$diffexpressed[is.na(tab$padj)] <- "UNTESTED_OR_FILTERED"
    write.csv(tab, file.path(out,paste0(nm,".ashr.csv")),row.names=FALSE)
    comparison_summary <- rbind(comparison_summary, data.frame(comparison=nm,
      denominator=pairs[[nm]][2], numerator=pairs[[nm]][1], genes=nrow(tab),
      padj_available=sum(!is.na(tab$padj)), FDR_below_0.05=sum(tab$padj<0.05,na.rm=TRUE),
      UP=sum(tab$diffexpressed=="UP"), DOWN=sum(tab$diffexpressed=="DOWN"),
      missing_padj=sum(is.na(tab$padj))))
  }
  write.csv(comparison_summary,file.path(out,"contrast_summary.csv"),row.names=FALSE)
  maine <- shrunk$Maine_29C_vs_21C
  raw <- results(dds,contrast=c("group","Maine_29C","Maine_21C"),alpha=0.05)
  png(file.path(out,"Maine_MA_raw_vs_ashr.png"),width=1800,height=800,res=160)
  par(mfrow=c(1,2),mar=c(5,5,4,1))
  plotMA(raw,ylim=c(-3,3),main="Maine 29C / 21C: unshrunken")
  plotMA(maine,ylim=c(-3,3),main="Maine 29C / 21C: ashr")
  dev.off()
  res_df <- data.frame(gene=rownames(maine),as.data.frame(maine),row.names=NULL)
  res_df <- res_df[!is.na(res_df$padj),]
  res_df$diffexpressed <- ifelse(res_df$padj<0.05 & res_df$log2FoldChange>1,"UP",
                               ifelse(res_df$padj<0.05 & res_df$log2FoldChange< -1,"DOWN","NOT"))
  volcano <- ggplot(res_df,aes(log2FoldChange,-log10(pmax(padj,.Machine$double.xmin)),color=diffexpressed))+
    geom_point(alpha=0.6,size=1)+
    scale_color_manual(values=c(DOWN="#2667b8",NOT="grey70",UP="#c43b38"))+
    geom_vline(xintercept=c(-1,1),linetype="dashed")+
    geom_hline(yintercept=-log10(0.05),linetype="dashed")+
    theme_minimal(base_size=12)+labs(title="Maine: 29C versus 21C",x="Shrunken log2 fold change (ashr)",
    y="-log10 adjusted p-value",color="Expression")
  ggsave(file.path(out,"Maine_volcano_ashr.png"),volcano,width=9,height=6,dpi=180)
  normalized_counts <- data.frame(gene=rownames(dds),counts(dds,normalized=TRUE),check.names=FALSE)
  write.csv(normalized_counts,file.path(out,"Dmel_NormCounts.DGE.csv"),row.names=FALSE)
  # Bounded row clustering avoids quadratic memory use on all 13,358 genes.
  mat <- assay(rld)
  variance <- apply(mat,1,var)
  top <- head(order(variance,decreasing=TRUE),1000L)
  mat <- mat[top, , drop=FALSE]
  stopifnot(all(apply(mat,1,sd)>0))
  annotation <- samples[,c("Temperature","Geographic.Location"),drop=FALSE]
  pheatmap(mat,scale="row",show_rownames=FALSE,border_color=NA,
           annotation_col=annotation,fontsize=9,
           main="Top 1,000 variable genes (rlog, row z-scores)",
           filename=file.path(out,"Dmel_variable_gene_heatmap.png"),width=10,height=8)
  write.csv(data.frame(gene=rownames(mat)),file.path(out,"heatmap_gene_selection.csv"),row.names=FALSE)
  org_db <- org.Dm.eg.db::org.Dm.eg.db
  stopifnot("FLYBASECG" %in% keytypes(org_db))
  universe_input <- unique(sub("^Dmel_","",res_df$gene))
  universe <- intersect(universe_input,keys(org_db,keytype="FLYBASECG"))
  write.csv(data.frame(gene_id=universe_input,mapped=universe_input %in% universe),
            file.path(out,"GO_identifier_mapping.csv"),row.names=FALSE)
  # Match course universe: genes with nonmissing padj for the same comparison.
  # clusterProfiler further intersects with genes annotated to the chosen ontology.
  queries <- list(All=res_df$gene[res_df$diffexpressed!="NOT"],
                  Up=res_df$gene[res_df$diffexpressed=="UP"],
                  Down=res_df$gene[res_df$diffexpressed=="DOWN"])
  enrichments <- list()
  go_summary <- data.frame()
  for (nm in names(queries)) {
    query <- intersect(unique(sub("^Dmel_","",queries[[nm]])),universe)
    ego <- enrichGO(gene=query,universe=universe,OrgDb=org_db,keyType="FLYBASECG",ont="BP",
                    pAdjustMethod="BH",pvalueCutoff=0.05,qvalueCutoff=0.05,readable=TRUE)
    enrichments[[nm]] <- ego
    table <- as.data.frame(ego)
    write.csv(table,file.path(out,paste0("Maine_21C_29C.",nm,"_DEGs.GOEnrichment.csv")),row.names=FALSE)
    go_summary <- rbind(go_summary,data.frame(set=nm,query_genes=length(queries[[nm]]),
      mapped_query_genes=length(query),mapped_universe=length(universe),BP_terms=nrow(table)))
    if (nrow(table)>0L) {
      p <- dotplot(ego,showCategory=min(20L,nrow(table)))+
        ggtitle(paste("Maine 29C / 21C:",nm,"DEGs, biological process"))
      ggsave(file.path(out,paste0("GO_BP_",nm,".png")),p,width=11,height=9,dpi=160)
    }
  }
  write.csv(go_summary,file.path(out,"GO_summary.csv"),row.names=FALSE)
  if (nrow(as.data.frame(enrichments$All))>=2L) {
    ego_sim <- enrichplot::pairwise_termsim(enrichments$All)
    p <- enrichplot::emapplot(ego_sim,showCategory=min(20L,nrow(as.data.frame(ego_sim))))+
      ggtitle("Maine DEGs: similarity among enriched BP terms")
    ggsave(file.path(out,"GO_BP_network.png"),p,width=12,height=9,dpi=160)
  }
  # The handout also suggests exploring all three GO ontologies for upregulated genes.
  up_all <- enrichGO(gene=intersect(sub("^Dmel_","",queries$Up),universe),universe=universe,
    OrgDb=org_db,keyType="FLYBASECG",ont="ALL",pAdjustMethod="BH",pvalueCutoff=0.05,
    qvalueCutoff=0.05,readable=TRUE)
  write.csv(as.data.frame(up_all),file.path(out,"Maine_Up_GO_all_ontologies.csv"),row.names=FALSE)
  if(nrow(as.data.frame(up_all))>0L) {
    p <- enrichplot::dotplot(up_all,showCategory=10,split="ONTOLOGY")+
      facet_grid(ONTOLOGY~.,scales="free_y")+ggtitle("Maine upregulated DEGs by ontology")
    ggsave(file.path(out,"GO_Up_all_ontologies.png"),p,width=11,height=12,dpi=160)
  }
  save(dds,rld,samples,shrunk,res_df,normalized_counts,org_db,enrichments,comparison_summary,go_summary,
       file=file.path(local_out,"DGE_follow_up_workspace.RData"))
  capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
  capture.output(AnnotationDbi::metadata(org_db),file=file.path(out,"GO_database_metadata.txt"))
  expected <- c("contrast_summary.csv","GO_summary.csv","Maine_volcano_ashr.png",
                "Maine_MA_raw_vs_ashr.png","Dmel_variable_gene_heatmap.png")
  stopifnot(all(file.exists(file.path(out,expected))))
  jsonlite::write_json(list(completed=TRUE,fit_reused=TRUE,original_input_checksums_match=TRUE,
      genes=nrow(dds),samples=ncol(dds),comparison_summary=comparison_summary,GO_summary=go_summary,
      heatmap_genes=nrow(mat),universe_with_padj=nrow(res_df),universe_mapped=length(universe)),
      file.path(out,"run_status.json"),pretty=TRUE,auto_unbox=TRUE)
  print(comparison_summary); print(go_summary)
  invisible(list(dds=dds,results=shrunk,GO=enrichments))
}
dge_follow_up <- run_dge_follow_up()
