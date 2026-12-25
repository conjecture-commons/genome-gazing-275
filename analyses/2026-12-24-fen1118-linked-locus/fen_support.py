"""Summarize competitive mapping to the two coassembled bins."""

import csv
import gzip
from collections import Counter, defaultdict
from itertools import groupby
from operator import itemgetter
from pathlib import Path
from statistics import median

root = Path("results/fen1118")
genes = list(csv.DictReader((root / "genes.tsv").open(), delimiter="\t"))
prefixes = ("CAZBIU", "CAZTTW")
selected = [g for g in genes if g["contig"].startswith(prefixes)]
loci = {g["contig"] for g in selected}
junctions = {}
for p in prefixes:
    u, o = [g for g in selected if g["contig"].startswith(p) and g["kind"] != "SE"]
    assert u["contig"] == o["contig"]
    junctions[u["contig"]] = (
        max(int(u["start"]), int(o["start"])) - 1,
        min(int(u["end"]), int(o["end"])),
    )


def save(name, rows):
    with (root / name).open("w") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def records(f, sizes):
    for line in f:
        if line.startswith("@SQ"):
            fields = line.split()
            sizes[fields[1][3:]] = int(fields[2][3:])
        if line.startswith("@"):
            continue
        r = line.rstrip().split("\t")
        flag = int(r[1])
        if flag & (4 | 256 | 2048) or int(r[4]) < 30 or r[5] != "151M":
            continue
        nm = int(next(v[5:] for v in r[11:] if v.startswith("NM:i:")))
        if nm > 3:
            continue
        yield r[0], r[2], int(r[3]) - 1, nm, flag


stats = []
summary = []
edges = []
for run in ("SRR8464962", "SRR8465028"):
    sizes = {}
    bases = Counter()
    depth = {g["contig"]: [0] * int(g["bp"]) for g in selected}
    span = defaultdict(set)
    bridge = Counter()
    with gzip.open(root / "cache" / (run + ".sam.gz"), "rt") as f:
        for name, group in groupby(records(f, sizes), itemgetter(0)):
            pair = list(group)
            if len(pair) == 2 and pair[0][1] != pair[1][1]:
                bridge[tuple(sorted((pair[0][1], pair[1][1])))] += 1
            for _, c, s, nm, flag in pair:
                bases[c] += 151
                if c not in depth:
                    continue
                for i in range(s, s + 151):
                    depth[c][i] += 1
                if c in junctions:
                    l, h = junctions[c]
                    if s <= l - 30 and s + 151 >= h + 30 and nm == 0:
                        span[c].add(s)
    for (x, y), n in bridge.items():
        if x in loci or y in loci:
            edges.append({"run": run, "left": x, "right": y, "pairs": n})
    for c, size in sizes.items():
        stats.append(
            {"run": run, "contig": c, "bp": size, "mean": round(bases[c] / size, 3)}
        )
    for g in selected:
        c = g["contig"]
        d = depth[c][int(g["start"]) - 1 : int(g["end"])]
        bg = [
            bases[k] / v
            for k, v in sizes.items()
            if v >= 4000 and k.startswith(c[:6]) and k not in loci
        ]
        summary.append(
            {
                "run": run,
                "acc": g["acc"],
                "kind": g["kind"],
                "contig": c,
                "gene_depth": round(sum(d) / len(d), 3),
                "covered_pct": round(100 * sum(i > 0 for i in d) / len(d), 2),
                "minimum": min(d),
                "contig_depth": round(bases[c] / sizes[c], 3),
                "background_n": len(bg),
                "background_median": round(median(bg), 3),
                "junction_starts": len(span[c]) if g["kind"] == "U" else "",
                "direct_pairs": sum(
                    n
                    for (x, y), n in bridge.items()
                    if c in (x, y) and x in loci and y in loci and x[:6] == y[:6]
                ),
            }
        )
save("support.tsv", summary)
save("depth.tsv", stats)
if edges:
    save("edges.tsv", edges)
