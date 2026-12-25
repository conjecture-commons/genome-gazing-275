"""Trace the next coding sequence on the SE-facing side of the conserved flank and check for intervening gaps."""

import csv
import gzip
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor

from fen_panel import SeqIO, cache, proteins, root


def write(name, fields, rows):
    with (root / name).open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(fields.split())
        w.writerows(rows)


cl = {s: q for q, s in (l.split() for l in (cache / "core_cluster.tsv").open())}
h = defaultdict(dict)
for r in csv.DictReader((root / "context.tsv").open(), delimiter="\t"):
    if r["rank"] == "1":
        h[r["acc"]][r["query"]] = r["gene"]


def run(a):
    path = cache / (a + ".fna.gz")
    raw, coords = proteins(path)
    with gzip.open(path, "rt") as f:
        dna = {r.id: str(r.seq) for r in SeqIO.parse(f, "fasta")}
    k = h[a]["c0_323"]
    c, x, y, t, n = coords[k]
    i, j = k.split("_")
    nxt = i + "_" + str(int(j) - t)
    if nxt not in coords:
        return [a, k, c, t, x, y, n, "", "", "", "", "", "", "", ""]
    _, l, r, _, _ = coords[nxt]
    span = dna[c][min(x, l) - 1 : max(y, r)]
    u = h[a].get("c0_318")
    shared = u and coords[u][0] == c
    full = dna[c][min(coords[u][1], l) - 1 : max(coords[u][2], r)] if shared else ""
    return [
        a,
        k,
        c,
        t,
        x,
        y,
        n,
        nxt,
        len(raw[nxt]),
        cl[a + "|" + nxt],
        sum(v not in "ACGT" for v in span),
        len(full),
        sum(v not in "ACGT" for v in full),
        min(l - 1, n - r),
        l - y if t == -1 else x - r,
    ]


if __name__ == "__main__":
    with ProcessPoolExecutor(6) as p:
        write(
            "sites.tsv",
            "acc anchor contig strand start end contig_bp next_gene aa cluster ambiguous_pair bp_from_U ambiguous_from_U next_edge_bp coordinate_difference",
            list(p.map(run, [a for a in sorted(h) if "c0_323" in h[a]])),
        )
