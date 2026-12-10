#!/bin/bash
#SBATCH --job-name=cacao_qmd
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=01:00:00
set -euo pipefail
cd "$HOME/scr10/Biol404L/CHOCOLATE_2026-11-09"
root="$PWD"
src="$root/scripts/cacao_guided"
out="$root/poster_figures/qmd"
mkdir -p "$out"
exec 8>"$root/logs/qmd-render.lock"
flock 8
if [[ -f "$out/qmd.complete" ]] && cmp -s "$out/cacao-guided-chunks.R" "$src/cacao-guided-chunks.R" && cmp -s "$out/qmd-inputs.R" "$src/cacao-figures.R"; then exit 0; fi
cp "$root/poster_figures/Salmon-index-lengths.tsv" "$out/"
r=$(cat "$root/logs/guided_R_path.txt")
"$r" --vanilla "$src/cacao-figures.R" qmd "$root" "$out"
for stem in 01-Cacao-PCA-QMD 02a-Cacao-MA-unshrunken-QMD 02b-Cacao-MA-apeglm-QMD; do
    test -s "$out/$stem.png" && test -s "$out/$stem.pdf"
done
test -s "$out/Cultivated-vs-Wild-DESeq2-QMD.csv"
cp "$src/cacao-guided-chunks.R" "$out/"
cp "$src/cacao-figures.R" "$out/qmd-inputs.R"
touch "$out/qmd.complete"
