"""Test the proposed 42-base overlap against end-mapped reads in either bin's source library."""

import csv
import gzip
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import reverse_complement

root = Path("results/fen1118")
cache = root / "cache"
seqs = {r.id: str(r.seq) for r in SeqIO.parse(cache / "joint.fa", "fasta")}
x, y = "CAZTTW010000514.1", "CAZTTW010000244.1"
left = reverse_complement(seqs[x])
right = seqs[y]
ref = left[-242:] + right[42:242]
assert [i for i in range(42) if left[-42 + i] != right[i]] == [27]
rows = []
for run in ("SRR8464962", "SRR8465028"):
    with gzip.open(cache / (run + ".sam.gz"), "rt") as f:
        for line in f:
            if line.startswith("@") or (x not in line and y not in line):
                continue
            t = line.split()
            if (
                t[2] not in (x, y)
                or int(t[3]) > 151
                or len(t[9]) != 151
                or int(t[1]) & 2308
            ):
                continue
            s = reverse_complement(t[9]) if t[2] == x else t[9]
            qual = t[10][::-1] if t[2] == x else t[10]
            n, i = min(
                (sum(a != b for a, b in zip(s, ref[i : i + 151])), i)
                for i in range(len(ref) - 150)
            )
            if n > 15 and t[6] not in (x, y):
                continue
            if t[6] not in (x, y) and (i + 151 <= 242 or i >= 200):
                continue
            pad = min(200 - i, i + 151 - 242)
            rows.append(
                [
                    t[0],
                    1 if int(t[1]) & 64 else 2,
                    t[2],
                    t[3],
                    t[4],
                    t[5],
                    t[11],
                    t[6],
                    t[7],
                    i - 200,
                    n,
                    pad,
                    ord(qual[227 - i]) - 33 if i <= 227 < i + 151 else "",
                    min(ord(q) - 33 for q in qual),
                    s,
                ]
            )
with (root / "join.tsv").open("w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(
        [
            "spot",
            "mate",
            "contig",
            "pos",
            "mapq",
            "cigar",
            "tag",
            "next",
            "next_pos",
            "offset",
            "mismatches",
            "min_flank",
            "allele_q",
            "minimum_q",
            "oriented_sequence",
        ]
    )
    w.writerows(rows)
