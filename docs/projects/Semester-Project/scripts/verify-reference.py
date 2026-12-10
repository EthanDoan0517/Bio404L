"""Administrative identity check of archived reference sequences before importing class Salmon estimates."""
import csv
import gzip
import hashlib
import sys
from pathlib import Path

def verify(fasta, mapping, adjustments=None):
    with mapping.open(encoding="utf-8") as handle:
        expected = {r["transcript_id"]: (int(r["reference_length"]), r["sequence_sha256"])
                    for r in csv.DictReader(handle, delimiter="\t")}
    seen = set()
    clipped = []
    current = None
    def check(name, length, digest, trailing_a):
        if name in seen or expected.get(name) != (length, digest.hexdigest()):
            raise ValueError(f"Reference mismatch at transcript {name}. Review index and annotation.")
        seen.add(name)
        if trailing_a >= 10:
            if trailing_a == length:
                raise ValueError(f"All-A target {name} requires review.")
            clipped.append((name, length, trailing_a, length-trailing_a))
    with gzip.open(fasta, "rt") if fasta.suffix == ".gz" else fasta.open() as seqs:
        for line in seqs:
            if line.startswith(">"):
                if current is not None:
                    check(current, length, digest, trailing_a)
                current = line[1:].split()[0]
                length, trailing_a, digest = 0, 0, hashlib.sha256()
            elif line.strip():
                seq = line.strip().upper().encode("ascii")
                digest.update(seq)
                length += len(seq)
                tail = len(seq) - len(seq.rstrip(b"A"))
                trailing_a = trailing_a + tail if tail == len(seq) else tail
        if current is not None:
            check(current, length, digest, trailing_a)
    if len(seen) != len(expected):
        raise ValueError(f"Only {len(seen)} of {len(expected)} annotated transcripts found.")
    print(f"Verified {len(seen)} transcript IDs, lengths and sequence hashes against the cacao gene map.")
    if adjustments:
        with adjustments.open("w", newline="", encoding="utf-8") as handle:
            w = csv.writer(handle, delimiter="\t", lineterminator="\n")
            w.writerow(["transcript_id","fasta_length","terminal_A_count","expected_index_length"])
            w.writerows(clipped)
        print(f"{len(clipped)} transcripts end in at least 10 As. Wrote the independently predicted Salmon index lengths.")

if __name__ == "__main__":
    verify(Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]) if len(sys.argv)>3 else None)

