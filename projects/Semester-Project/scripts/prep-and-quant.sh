#!/bin/bash
#SBATCH --job-name=cacao_full
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00

# sra-fastqc-trim.qmd: Downloading SRA datasets, Unpacking SRA datasets, Trimming raw SRA datasets.
# txpt-quantification.qmd: Quantify Transcript Abundance!
# AI-assisted adaptation: sample names, input validation, batching and output bookkeeping.
set -euo pipefail
root="$HOME/scr10/Biol404L/CHOCOLATE_2026-11-09"
tools="$root/scripts/cacao_guided"
salmon_bin=$1
shift
threads=8
for sample in "$@"; do
    group=$(awk -F, -v id="$sample" '{gsub(/"/,""); if ($1==id) print $2}' "$tools/samples.csv")
    case "$group" in Wild|Cultivated) ;; *) echo "Unknown group for $sample"; exit 1 ;; esac
    tag=${group}_${sample}
    raw="$root/raw/$tag"
    fwd="$root/trimmed/$tag.Fwd.20q.80nt.fastq.gz"
    rev="$root/trimmed/$tag.Rev.20q.80nt.fastq.gz"
    report="$root/qc/$tag.fastp.html"
    quant="$root/quant/$sample"
    echo "START $sample ($group)"
    if [[ -f "$quant/GUIDED_COMPLETE" && -s "$quant/quant.sf" ]]; then continue; fi
    if [[ "$sample" != SRR3217276 ]]; then
        # The first sample already has its own recorded download, unpack and trimming jobs.
        cd "$root/raw"
        if [[ ! -f "$raw/GUIDED_UNPACKED" ]]; then
            prefetch -v "$sample"
            parallel-fastq-dump --split-files --gzip --threads "$threads" -s "$sample" -O "$tag"
            test -s "$raw/${sample}_1.fastq.gz" && test -s "$raw/${sample}_2.fastq.gz" || exit 1
            touch "$raw/GUIDED_UNPACKED"
        fi
        if [[ ! -f "$raw/GUIDED_TRIMMED" ]]; then
            cd "$raw"
            fastp -i "${sample}_1.fastq.gz" -I "${sample}_2.fastq.gz" \
                  -o "$fwd" -O "$rev" -h "$report" -R "$tag Report" -q 20 -l 80 -w "$threads" -r
            test -s "$report" && test -s "$fwd" && test -s "$rev" || exit 1
            touch "$raw/GUIDED_TRIMMED"
        fi
    fi
    test -s "$fwd" && test -s "$rev" && test -s "$report" && test -s "$raw/fastp.json" || { echo "Trim outputs missing for $sample"; exit 1; }
    # Use the Salmon installation from the build-index environment and the existing index.
    test -s "$root/reference/cacao_index/index.ssi"
    if [[ -e "$quant" ]]; then echo "Existing unverified $quant; inspect before reusing."; exit 1; fi
    work="$root/quant/.${sample}.${SLURM_JOB_ID}"
    "$salmon_bin" quant -i "$root/reference/cacao_index" -l A -1 "$fwd" -2 "$rev" -p "$threads" -o "$work"
    test -s "$work/quant.sf" && test -s "$work/aux_info/meta_info.json" || exit 1
    cp "$raw/fastp.json" "$work/fastp.json"
    touch "$work/GUIDED_COMPLETE"
    mv -T "$work" "$quant"
    echo "QUANTIFIED $sample"
done

