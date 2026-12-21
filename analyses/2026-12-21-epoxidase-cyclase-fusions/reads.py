"""Check DNA continuity across one predicted fusion in a complete source library."""

import csv
import gzip
import sys
from pathlib import Path

import mappy
from Bio import SeqIO

HERE = Path(__file__).parent
with (HERE / "dual.tsv").open() as f:
    row = next(
        x for x in csv.DictReader(f, delimiter="\t") if x["acc"] == "GCA_964478315.1"
    )
ref = Path(sys.argv[1]) / (row["acc"] + ".fna.gz")
with gzip.open(ref, "rt") as f:
    contig = next(r.seq for r in SeqIO.parse(f, "fasta") if r.id == row["contig"])
end = int(row["end"])
assert row["strand"] == "-1"
gene = contig[int(row["start"]) - 1 : end].reverse_complement()
left, right = 409 * 3, (478 - 1) * 3
whole = mappy.Aligner(str(ref), preset="sr", n_threads=1)
target = mappy.Aligner(seq=str(gene), preset="sr", n_threads=1)
count = 0
with Path(sys.argv[3]).open("w") as out:
    w = csv.writer(out, delimiter="\t", lineterminator="\n")
    w.writerow(["spot", "mate", "start", "end", "strand", "mapq", "edits", "cigar"])
    for mate in [1, 2]:
        path = Path(sys.argv[2]) / f"SRR5189948_{mate}.fastq"
        assert path.is_file()
        for name, s, q in mappy.fastx_read(str(path)):
            count += 1
            if next(target.map(s), None) is None:
                continue
            for h in whole.map(s):
                if (
                    h.ctg != row["contig"]
                    or not h.is_primary
                    or h.mapq < 30
                    or h.mlen / h.blen < 0.97
                    or h.q_en - h.q_st < 0.85 * len(s)
                ):
                    continue
                x, y = end - h.r_en, end - h.r_st
                if x < right and y > left:
                    w.writerow([name, mate, x, y, -h.strand, h.mapq, h.NM, h.cigar_str])
assert count == 63104848
