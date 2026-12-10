"""Build a Salmon target FASTA and GeneID map from matching RefSeq files."""

import argparse
import csv
import gzip
from pathlib import Path
import re

ASSEMBLY = "GCF_053813885.1_ASM5381388v1"
ATTRIBUTE = re.compile(r'(\w+) "([^"]*)"')
GENE_ID = re.compile(r'\bGeneID:(\d+)\b')
CODING_TRANSCRIPT = re.compile(r'(?:NM|XM)_\d+\.\d+')


def gtf_maps(path):
    coding_genes = {}
    transcripts = {}
    with gzip.open(path, "rt", encoding="utf-8") as source:
        for line in source:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            feature = fields[2]
            if feature not in ("gene", "transcript"):
                continue
            gene_id = GENE_ID.search(fields[8])
            if gene_id is None:
                continue
            gene_id = gene_id[1]
            attrs = dict(ATTRIBUTE.findall(fields[8]))
            if feature == "gene" and attrs.get("gene_biotype") == "protein_coding":
                coding_genes[gene_id] = (
                    attrs.get("gene", attrs.get("gene_id", "")),
                    attrs.get("description", ""),
                )
            if feature == "transcript":
                transcript = attrs.get("transcript_id", "")
                if CODING_TRANSCRIPT.fullmatch(transcript):
                    previous = transcripts.setdefault(transcript, gene_id)
                    if previous != gene_id:
                        raise ValueError(f"Conflicting GeneIDs for {transcript}")
    return {tx: gene for tx, gene in transcripts.items() if gene in coding_genes}, coding_genes


def fasta_records(path):
    with gzip.open(path, "rt", encoding="utf-8") as source:
        accession = None
        sequence = []
        for line in source:
            if line.startswith(">"):
                if accession is not None:
                    yield accession, sequence
                accession = line[1:].split()[0]
                sequence = []
            else:
                sequence.append(line.strip())
        if accession is not None:
            yield accession, sequence


def genome_ids(path):
    with gzip.open(path, "rt", encoding="utf-8") as source:
        return [line[1:].split()[0] for line in source if line.startswith(">")]


def write_table(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("refseq_dir", type=Path)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    mapping, genes = gtf_maps(args.refseq_dir / f"{ASSEMBLY}_genomic.gtf.gz")
    decoys = genome_ids(args.refseq_dir / f"{ASSEMBLY}_genomic.fna.gz")
    if not decoys or len(set(decoys)) != len(decoys) or set(decoys).intersection(mapping):
        raise ValueError("Invalid or overlapping genome sequence IDs")

    included = {}
    too_short = set()
    targets = args.output_dir / "Cacao-Transcriptome.Final.fasta"
    with targets.open("w", encoding="ascii", newline="\n") as output:
        for tx, lines in fasta_records(args.refseq_dir / f"{ASSEMBLY}_rna.fna.gz"):
            if tx not in mapping:
                continue
            if tx in included or tx in too_short:
                raise ValueError(f"Repeated RNA FASTA accession {tx}")
            if sum(map(len, lines)) < 31:
                too_short.add(tx)
                continue
            output.write(f">{tx}\n")
            output.writelines(f"{line}\n" for line in lines)
            included[tx] = mapping[tx]

    missing = set(mapping).difference(included, too_short)
    if missing or not included:
        raise ValueError(f"Missing RNA sequences for {len(missing)} coding GTF IDs: {sorted(missing)[:10]}")

    gene_ids = sorted(set(included.values()), key=int)
    write_table(args.output_dir / "tx2gene.tsv", ["transcript_id", "gene_id"], included.items())
    write_table(args.output_dir / "genes.tsv", ["gene_id", "symbol", "description"],
                ((gene_id, *genes[gene_id]) for gene_id in gene_ids))
    (args.output_dir / "decoys.txt").write_text("\n".join(decoys) + "\n", encoding="ascii", newline="\n")
    print(f"{len(included):,} coding RNA targets for {len(gene_ids):,} genes")
    print(f"{len(too_short):,} targets below 31 bases; {len(decoys):,} genomic decoys")


if __name__ == "__main__":
    main()
