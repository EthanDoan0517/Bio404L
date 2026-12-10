#!/bin/bash
#SBATCH --job-name=cacao_R
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --mem=12G
#SBATCH --time=01:30:00

# access-setup-hpc.qmd: Dealing with Containers (Conda for course software).
# diff-gene-expression.qmd: Preparing R-Studio; dge-wrap-up-viz.qmd: Installing the necessary R packages.
# Runtime adaptation: install these class packages in an isolated scratch environment on Bora.
set -euo pipefail
root="$HOME/scr10/Biol404L/CHOCOLATE_2026-11-09"
conda_exe=$1
target="$root/envs/cacao_poster_R"
check='quit(status=as.integer(!all(vapply(c("DESeq2","tximport","apeglm","ggplot2","jsonlite"),requireNamespace,logical(1),quietly=TRUE))))'
if command -v Rscript >/dev/null && Rscript -e "$check"; then
    command -v Rscript > "$root/logs/guided_R_path.txt"
elif [[ -x "$target/bin/Rscript" ]] && "$target/bin/Rscript" -e "$check"; then
    echo "$target/bin/Rscript" > "$root/logs/guided_R_path.txt"
else
    test ! -e "$target" || { echo "Existing incomplete R environment: $target"; exit 1; }
    CONDA_PKGS_DIRS="$root/envs/package_cache" "$conda_exe" create -y -p "$target" \
        -c conda-forge -c bioconda --strict-channel-priority r-base r-ggplot2 r-jsonlite \
        bioconductor-deseq2 bioconductor-tximport bioconductor-apeglm
    "$target/bin/Rscript" -e "$check"
    echo "$target/bin/Rscript" > "$root/logs/guided_R_path.txt"
fi
cat "$root/logs/guided_R_path.txt"

