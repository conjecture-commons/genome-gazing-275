"""Count read-level agreement in the supported coding interval without retaining raw reads."""

import csv
import functools
import gzip
import operator
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import mappy
from Bio import SeqIO
from Bio.Seq import reverse_complement

HERE = Path(__file__).parent


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def run(m):
    acc = "GCA_964478315.1"
    start, end = 1227, 1431
    gene = next(r for r in read(HERE / "dual.tsv") if r["acc"] == acc)
    with gzip.open(Path(sys.argv[1]) / (acc + ".fna.gz"), "rt") as f:
        ref = next(
            str(r.seq[int(gene["start"]) - 1 : int(gene["end"])].reverse_complement())
            for r in SeqIO.parse(f, "fasta")
            if r.id == gene["contig"]
        )
    targets = {r["spot"]: r for r in read(HERE / "junction.tsv") if r["mate"] == str(m)}
    data = []
    for name, seq, q in mappy.fastx_read(
        str(Path(sys.argv[2]) / f"SRR5189948_{m}.fastq")
    ):
        if name not in targets:
            continue
        r = targets.pop(name)
        i = int(r["start"])
        j = int(r["end"])
        if r["strand"] == "-1":
            seq = reverse_complement(seq)
            q = q[::-1]
        assert r["cigar"] == str(j - i) + "M"
        shifts = [
            (sum(a != b for a, b in zip(seq[s : s + j - i], ref[i:j])), s)
            for s in range(len(seq) - (j - i) + 1)
        ]
        nm, s = min(shifts)
        assert nm == int(r["edits"]) and sum(v == nm for v, _ in shifts) == 1
        for k in range(max(start, i), min(end, j)):
            data.append((k, name, ref[k], seq[s + k - i], ord(q[s + k - i]) - 33))
        if not targets:
            break
    assert not targets
    return data


if __name__ == "__main__":
    with ProcessPoolExecutor(2) as pool:
        data = functools.reduce(operator.iadd, pool.map(run, [1, 2]), [])
    rows = []
    for k in sorted({v[0] for v in data}):
        entries = [r for r in data if r[0] == k]
        rows.append(
            {
                "offset": k,
                "spots": len({n for _, n, _, _, _ in entries}),
                "agree_q20": len(
                    {n for _, n, a, b, q in entries if a == b and q >= 20}
                ),
                "disagree_q20": len(
                    {n for _, n, a, b, q in entries if a != b and q >= 20}
                ),
            }
        )
    assert len(rows) == 204
    with Path(sys.argv[3]).open("w") as f:
        writer = csv.DictWriter(
            f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)
    print(
        len(rows),
        min(r["agree_q20"] for r in rows),
        sum(r["disagree_q20"] for r in rows),
    )
