"""Descriptive, unrooted quartet checks, one representative per species."""

import csv
from collections import Counter
from itertools import product
from pathlib import Path

from Bio import SeqIO

root = Path("results/fen-history")
markers = list(csv.DictReader((root / "markers.tsv").open(), delimiter="\t"))
seq = {
    k: {r.id: str(r.seq) for r in SeqIO.parse(root / (k + ".faa"), "fasta")}
    for k in ["core", "OSC", "U"]
}
panel = {
    r["acc"]: r for r in csv.DictReader((root / "panel.tsv").open(), delimiter="\t")
}
common = sorted(set.intersection(*(set(d) for d in seq.values())))


def acc(n):
    return "GCA_" + n + ".1"


sets = [
    [acc("003136095"), acc("017881285")],
    [a for a in common if panel[a]["tax"].startswith("Fen-1137 ")],
    [acc("963782545"), acc("963824555"), acc("963796685"), acc("964616265")],
    [acc("963849735"), acc("964491625")],
]


def vote(v):
    if v.count(max(v)) != 1:
        return "tie"
    return ["AB_CD", "AC_BD", "AD_BC"][v.index(max(v))]


def count(cols):
    v = [0, 0, 0]
    for a, b, c, d in cols:
        if "-" in (a, b, c, d):
            continue
        if a == b and c == d and a != c:
            v[0] += 1
        elif a == c and b == d and a != b:
            v[1] += 1
        elif a == d and b == c and a != b:
            v[2] += 1
    return v


with (root / "quartets.tsv").open("w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(
        [
            "A",
            "B",
            "C",
            "D",
            "alignment",
            "AB_CD",
            "AC_BD",
            "AD_BC",
            "most",
            "markers_AB_CD",
            "markers_AC_BD",
            "markers_AD_BC",
            "ties",
        ]
    )
    for q in product(*sets):
        for k, d in seq.items():
            cols = list(zip(*(d[a] for a in q)))
            v = count(cols)
            extra = []
            if k == "core":
                tally = Counter()
                i = 0
                for m in markers:
                    j = i + int(m["sites"])
                    tally[vote(count(cols[i:j]))] += 1
                    i = j
                assert i == len(cols)
                extra = [tally[key] for key in ["AB_CD", "AC_BD", "AD_BC", "tie"]]
            w.writerow([*q, k, *v, vote(v), *(extra or [""] * 4)])
