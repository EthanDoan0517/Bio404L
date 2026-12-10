This is the analysis behind Ethan Doan and Hannah Daniel’s BIOL 404L cacao poster. The starting point for a classmate is the archived set of **20 full Salmon estimates**. No new sequencing download or cluster job is needed to inspect the figures or use those estimates.

## Inputs and software

- [Salmon estimates and transcript-to-gene map](records/salmon-estimates.zip) — the original 20 full `quant.sf` tables and the two transcript/gene ID columns required by tximport. The ZIP preserves the paths used in the local R scripts. Raw reads remain at [NCBI SRA, SRP071585](https://www.ncbi.nlm.nih.gov/sra?term=SRP071585).
- [Sample manifest](records/samples.csv) — 20 sequencing runs, 10 cultivated and 10 wild. BioSample, tissue and group were checked against the original spreadsheet. The SRR IDs identify the paired reads in the archive.
- [Reference assembly GCF_053813885.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_053813885.1/) — the index used 31,340 transcript targets. The project’s reference validation found terminal poly-A clipping in 12 transcripts.
- **Bora** ran read retrieval, fastp, Salmon 2.7.0 and the PCA/DESeq2/apeglm R job. The archived session recorded R 4.5.3, tximport 1.38.2 and DESeq2 1.50.2.
- **Local R / RStudio workflow** used the matching estimates for ashr and GO. Required packages are named in the source files, including ashr, AnnotationHub, clusterProfiler, enrichplot, pheatmap, dplyr and tibble. The GO database was cacao OrgDb **AH121027**, using GID keys. A separately versioned local RStudio session record was unavailable.

## Run order

**1. Obtain the inputs.** Clone the notebook repository. From the repository root, use the following setup in Bash (including Git Bash), in a new working directory outside the source tree. These are file-management steps for the paths expected by the archived code.

```bash
project="$PWD/projects/Semester-Project"
work="$(mktemp -d)"
cd "$work"
unzip -q "$project/records/salmon-estimates.zip"
mkdir -p "04 - Analysis Scripts/cacao_guided" "05 - Results and Figures/Poster figures/Supporting files"
cp "$project/records/samples.csv" "04 - Analysis Scripts/cacao_guided/"
cp "$project/scripts/cacao-guided-chunks.R" "$project"/scripts/cacao-poster-*.R "04 - Analysis Scripts/cacao_guided/"
```

**2. Reproduce the PCA, gene test and MA panels from the archived estimates.** The original [Bora batch entry point](scripts/run-qmd.sbatch) called [qmd-inputs.R](scripts/qmd-inputs.R), named `cacao-figures.R` on Bora, followed by [cacao-guided-chunks.R](scripts/cacao-guided-chunks.R). That cluster driver expects the original scratch layout and administrative QC receipts. To replay the same statistical chunks using the published inputs, open R in the working folder from step 1 and run:

```r
source("04 - Analysis Scripts/cacao_guided/cacao-poster-correlation.R")
dds$group <- relevel(dds$group, ref = "Wild")
out <- "05 - Results and Figures/Poster figures/Supporting files"
library(ggplot2)
source("04 - Analysis Scripts/cacao_guided/cacao-guided-chunks.R")
```

The import script creates `samples` and `dds` from the 20 estimates and two-column transcript map. The factor reference follows *Preparing today’s lab*, step 2. The Bora `qmd` chunk computes the PCA, filters genes with at least 10 counts summed across libraries, fits DESeq2, tests cultivated versus wild, and exports both MA panels. In the [DESeq2 table](records/Cultivated-vs-Wild-DESeq2-QMD.csv.gz), `log2FoldChange_unshrunken` gives the original direction, `log2FoldChange` contains apeglm estimates, and `padj` comes from the original test. The [shrinkage run record](records/Bora-qmd-731951.txt) reports three optimizer warnings.

**3. Reproduce the local ashr and GO results.** Open RStudio with the working directory set to the folder containing `03 - Data and Sample Info`. In one R session, source these original files in order:

```r
source("04 - Analysis Scripts/cacao_guided/cacao-poster-correlation.R")
source("04 - Analysis Scripts/cacao_guided/cacao-poster-follow-up.R")
source("04 - Analysis Scripts/cacao_guided/cacao-poster-go.R")
```

The [first script](scripts/cacao-poster-correlation.R) imports the 20 estimates and creates `dds`; its correlation plot is separate from the poster. The [follow-up](scripts/cacao-poster-follow-up.R) sets wild as the reference, fits DESeq2 and writes [ashr estimates](records/Cultivated-vs-Wild-ashr-QMD.csv.gz). The [GO script](scripts/cacao-poster-go.R) keeps adjusted *P* < 0.05 and absolute **ashr** log₂ fold change **> 1**, then supplies genes with nonmissing adjusted *P* to the enrichment background. The [all-selected Biological Process table](records/Cacao-All-GO-BP-QMD.csv) gives the effective annotated query (8 genes), annotated background (9,956), term-specific counts, gene IDs and adjusted values. The GO script displays the dot plot. Save from the plot window as in the guided lab.

**4. If starting from raw reads on Bora.** The historical [reference preparation](scripts/prepare_reference.py), [index script](scripts/index.sbatch) and [full-sample preparation and quantification script](scripts/prep-and-quant.sh) are provided for provenance. The index script fetches RefSeq assembly files and makes a decoy-aware index. Its staging location is `work/reference`; the final quantification jobs used `reference/cacao_index`. The archived [reference-check script](scripts/verify-reference.py) required the original four-column map with lengths and hashes. The public two-column map is sufficient for tximport. The quantification script takes the Salmon executable and SRR IDs as arguments. It retrieves paired reads, trims at Q20 with minimum length 80 and quantifies against the existing index. SRR3217276 was downloaded and trimmed in a separate earlier job, so this particular historical script expects its trimmed mates and QC report to exist. The saved bundle includes its complete estimate. The exact standalone first-run launcher is unverified. These are historical entry points, not a command to resubmit existing jobs.

## From data to poster figure

| Poster panel | File shown | Record behind it |
|---|---|---|
| PCA | [Full-cohort scatterplot](figures/Cacao-PCA-Group.svg) | [20 coordinates](records/QMD-PCA-coordinates.csv), [variance](records/QMD-PCA-variance.csv) and [display source](scripts/Cacao-PCA-group-panel.qmd.txt). For a local Quarto render, save the source as `Cacao-PCA-group-panel.qmd` beside the coordinate CSV. |
| MA, original and apeglm | [Original](figures/02a-Cacao-MA-unshrunken-QMD.png) and [shrunken](figures/02b-Cacao-MA-apeglm-QMD.png) | [Plotting chunk](scripts/cacao-guided-chunks.R) and [full gene table](records/Cultivated-vs-Wild-DESeq2-QMD.csv.gz). The same two panels appear side by side. |
| Biological Process | [GO dot plot](figures/05-Cacao-GO-BP-QMD.png) | [GO code](scripts/cacao-poster-go.R), [ashr input](records/Cultivated-vs-Wild-ashr-QMD.csv.gz), [term membership and ratios](records/Cacao-All-GO-BP-QMD.csv). The 37 → 23 → 8 → 4 counts come from the tables. |

## Guided-lab code trace

The sections and numbered steps refer to the actual maintained notebook sources. Dataset names, tissue/group labels, IDs and file paths are cacao substitutions.

| Stage | Notebook, section and chunk | Calls and arguments |
|---|---|---|
| Read preparation | [SRA lab](../../guided-labs/sra-fastqc-trim.qmd), Downloading SRA datasets step 4; Unpacking step 3; Trimming step 2 | `prefetch -v`, `parallel-fastq-dump --split-files --gzip --threads -s -O`, paired `fastp -i -I -o -O -h -R -q 20 -l 80 -w 8 -r`. |
| Reference and quantification | [Quantification lab](../../guided-labs/txpt-quantification.qmd), Preparing the Salmon index step 5; Quantify Transcript Abundance step 3 | `salmon index -p -d -i -t`; `salmon quant -i -l A -1 -2 -p -o`. Historical index exceptions are listed below. |
| Import and design | [DGE lab](../../guided-labs/diff-gene-expression.qmd), Putting Everything Together steps 5–8 | Named quantification files, `tximport(type="salmon", tx2gene=...)`, group factor and `DESeqDataSetFromTximport(..., colData=samples, design=~group)`. |
| PCA and display | [DGE lab](../../guided-labs/diff-gene-expression.qmd), Quality Checking BEFORE DGE steps 2–3; [DGE follow-up](../../guided-labs/dge-wrap-up-viz.qmd), Preparing today’s lab step 2 and Visualizing DGE datasets with R step 11 | `rlog(blind=TRUE)`, `plotPCA(intgroup=...)`, `relevel(ref=...)`, mapped x/y/color, `geom_point(size=1.5)`, `theme_minimal()`, `labs(x=...,y=...,color=...)`. The custom display uses archived coordinates. |
| Gene test and MA | [DGE lab](../../guided-labs/diff-gene-expression.qmd), Running the DGE Analysis steps 1–2; Assessing DGE Results steps 3–6 | `rowSums(counts(dds)) >= 10`, `DESeq`, `results(contrast=...,alpha=0.05)`, `lfcShrink(coef=...,type="apeglm",res=...)`, `plotMA(...,ylim=c(-2,2))`, CSV export. |
| ashr and selection | [DGE follow-up](../../guided-labs/dge-wrap-up-viz.qmd), Preparing today’s lab steps 1–3; Visualizing DGE datasets with R steps 1–3, 8–10 and 12 | Wild reference, `lfcShrink(contrast=...,type="ashr",alpha=0.05)`; gene-ID column, nonmissing adjusted *P*, `case_when` with strict ±1 cutoffs, and CSV export. |
| GO | [DGE follow-up](../../guided-labs/dge-wrap-up-viz.qmd), Gene Ontology Enrichment Analyses steps 2–11 | `AnnotationHub`, query and OrgDb selection, gene and universe lists, ID cleanup, `enrichGO(gene,universe,OrgDb,keyType,ont="BP",pAdjustMethod="BH",qvalueCutoff=0.05,readable=TRUE)`, `dotplot(showCategory=50)`. |

## Code provenance

The original script files are archived so the method can be checked. **Course-example limits:** the specific `plotPCA(returnData=TRUE)` and extraction of its variance attribute, scripted graphics-device sizes/DPI, the RefSeq preparation in Python, and the historical index flags `-k 31 --keepDuplicates` have no verified matching guided-lab chunk. The index log confirms duplicate retention. The course examples instead use a prepared reference, the index flags in the table, direct `plotPCA(rld,intgroup=...)`, and saving from the plot window. The correlation script also uses the abbreviated `pheatmap(annotation=...)` argument; the guided correlation example explicitly uses `annotation_col` and `annotation_row`. That heatmap is outside the poster. The driver's non-`qmd` modes include exploratory styling and were not used for the two poster MA panels.

Read-count and reference checks, filenames, job scheduling, file exports and panel assembly are project-specific support code. AI-assisted adaptations cover the cacao substitutions, R drivers, validation, automation and display/export wrappers. The original data and statistical estimates come from the archived project runs. For the historical figure page layout, see the [saved Quarto source](scripts/Cacao-titled-figures.qmd.txt). The notebook publication reuses the existing figures. No biological analysis was rerun for this publication.
