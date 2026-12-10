#!/bin/bash -l
#SBATCH --job-name=cacao-index
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --output=logs/index-%j.log
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"

module load miniforge3/24.9.2-0
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${CACAO_ENV:-biol404l-cacao}"
set -u

mkdir -p work/refseq
exec 9>work/index.lock
flock -n 9
if [[ -s work/reference/salmon_index/versionInfo.json ]]; then
  echo "Using existing completed reference and index."
  exit 0
fi
if [[ -e work/reference ]]; then
  echo "Move the incomplete work/reference folder aside before retrying." >&2
  exit 1
fi

assembly=GCF_053813885.1_ASM5381388v1
ftp="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/053/813/885/$assembly"
if [[ ! -s work/refseq/md5checksums.txt ]]; then
  curl -fLSs --retry 4 "$ftp/md5checksums.txt" -o work/refseq/md5checksums.txt.part
  mv work/refseq/md5checksums.txt.part work/refseq/md5checksums.txt
fi
for suffix in genomic.fna cds_from_genomic.fna genomic.gtf rna.fna; do
  file="${assembly}_${suffix}.gz"
  expected=$(awk -v name="./$file" '$2 == name { print $1 }' work/refseq/md5checksums.txt)
  [[ $expected =~ ^[0-9a-f]{32}$ ]]
  if [[ ! -f "work/refseq/$file" ]]; then
    curl -fLSs --retry 4 "$ftp/$file" -o "work/refseq/$file.part"
    printf '%s  %s\n' "$expected" "work/refseq/$file.part" | md5sum --check
    mv "work/refseq/$file.part" "work/refseq/$file"
  else
    printf '%s  %s\n' "$expected" "work/refseq/$file" | md5sum --check
  fi
done

temp=$(mktemp -d work/reference.XXXXXXXX)
trap 'rm -rf -- "$temp"' EXIT
python prepare_reference.py work/refseq "$temp" | tee "$temp/reference_summary.txt"
head -n 5 "$temp/Cacao-Transcriptome.Final.fasta"
cat "$temp/Cacao-Transcriptome.Final.fasta" > "$temp/gentrome.fasta"
gzip -dc "work/refseq/${assembly}_genomic.fna.gz" >> "$temp/gentrome.fasta"
salmon --version
salmon index -k 31 -p "$SLURM_CPUS_PER_TASK" --keepDuplicates \
  -d "$temp/decoys.txt" -i "$temp/salmon_index" -t "$temp/gentrome.fasta"
test -s "$temp/salmon_index/versionInfo.json"
rm -- "$temp/gentrome.fasta"
mv -T "$temp" work/reference
trap - EXIT
