"""Search original reads for exact sequence anchors on both sides of the proposed overlap."""

import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import reverse_complement

root = Path("results/fen1118")
cache = root / "cache"
seqs = {r.id: str(r.seq) for r in SeqIO.parse(cache / "joint.fa", "fasta")}
left = seqs["CAZTTW010000514.1"][::-1].translate(str.maketrans("ACGT", "TGCA"))
right = seqs["CAZTTW010000244.1"]
assert sum(x != y for x, y in zip(left[-42:], right[:42])) == 1
anchors = [left[-67:-42], right[42:67]]
with (root / "ends.tsv").open("w") as f:
    print("side", "overlap", "anchor", "copies_in_two_bins", sep="\t", file=f)
    for label, overlap, anchor in zip(
        ["left", "right"], [left[-42:], right[:42]], anchors
    ):
        print(
            label,
            overlap,
            anchor,
            sum(
                s.count(anchor) + s.count(reverse_complement(anchor))
                for s in seqs.values()
            ),
            sep="\t",
            file=f,
        )


def scan(path):
    words = [
        w.encode() for anchor in anchors for w in [anchor, reverse_complement(anchor)]
    ]
    rows = []
    with path.open("rb") as f:
        while chunk := f.read(32 * 1024 * 1024):
            chunk += f.readline()
            idxs = set()
            for word in words:
                i = chunk.find(word)
                while i != -1:
                    idxs.add(chunk.rfind(b"\n", 0, i) + 1)
                    i = chunk.find(word, i + 1)
            for i in sorted(idxs):
                fpos = f.tell()
                f.seek(max(0, fpos - len(chunk) + i - 256))
                lines = f.read(640).splitlines()
                f.seek(fpos)
                for j, line in enumerate(lines):
                    if not line.startswith(b"@SRR") or j + 3 >= len(lines):
                        continue
                    dna = lines[j + 1].decode()
                    if len(dna) != 151:
                        continue
                    for strand, s in [("+", dna), ("-", reverse_complement(dna))]:
                        l = s.find(anchors[0])
                        r = s.find(anchors[1])
                        if l < 0 and r < 0:
                            continue
                        start = l + 25 if l >= 0 else r - 42
                        ref = left[-230:] + right[42:230]
                        expected = ref[188 - start : 188 - start + 151]
                        diff = sum(x != y for x, y in zip(s, expected))
                        rows.append(
                            (
                                line.split()[0][1:].decode(),
                                path.name.split("_")[1][0],
                                strand,
                                l,
                                r,
                                start,
                                diff,
                                s,
                            )
                        )
    return set(rows)


if __name__ == "__main__":
    with ThreadPoolExecutor(4) as pool:
        rows = sorted(set.union(*pool.map(scan, sorted(cache.glob("SRR*_?.fastq")))))
    with (root / "anchor_reads.tsv").open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(
            [
                "spot",
                "mate",
                "strand",
                "left",
                "right",
                "overlap_start",
                "differences_left_allele",
                "oriented_read",
            ]
        )
        w.writerows(rows)
