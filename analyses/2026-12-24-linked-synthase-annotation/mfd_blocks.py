import csv
from pathlib import Path

root = Path("results/fen-gap")
targets = ["963723955", "963782545", "963796685", "963824555"]


def read(a):
    d = {}
    for row in csv.reader((root / (a + ".tsv")).open(), delimiter="\t"):
        q, _t, _p, _l, _r, _e, b = row
        if q not in d or float(b) > float(d[q][-1]):
            d[q] = row
    return d


maps = {a: read(a) for a in targets}
pos = {r["id"]: r for r in csv.DictReader((root / "coords.tsv").open(), delimiter="\t")}


def gene(a, c, i):
    return "GCA_" + a + ".1|c" + str(c) + "_" + str(i)


def scan(a, c, i, b):
    k = gene(a, c, i)
    if k not in pos:
        return
    p = pos[k]
    r = maps[b].get(k)
    if not r:
        return
    q, t, ident, l, r, _e, bits = r
    rev = maps[a].get(t)
    if (
        not rev
        or rev[1] != k
        or min(float(l), float(r), float(rev[3]), float(rev[4])) < 0.7
    ):
        return
    return [
        q,
        t,
        ident,
        l,
        r,
        bits,
        p["start"],
        p["end"],
        p["strand"],
        pos[t]["start"],
        pos[t]["end"],
        pos[t]["strand"],
    ]


rows = []
for a, c, i in [
    ("963824555", 0, 318),
    ("963796685", 7, 268),
    ("963782545", 1, 453),
    ("963723955", 8, 151),
]:
    for b in targets:
        if a == b:
            continue
        for j in range(i - 65, i + 66):
            hit = scan(a, c, j, b)
            if hit:
                rows.append(hit)
with (root / "anchors.tsv").open("w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(
        [
            "query",
            "target",
            "identity",
            "qcov",
            "tcov",
            "bits",
            "qstart",
            "qend",
            "qstrand",
            "tstart",
            "tend",
            "tstrand",
        ]
    )
    w.writerows(rows)
for a, c, i in [("963824555", 0, 318), ("963796685", 7, 268), ("963782545", 1, 453)]:
    for b in targets:
        if a == b:
            continue
        print(
            a,
            b,
            " ".join(
                str(j) + ":" + r[1].split("|")[1][1:]
                for j in range(i - 25, i + 26)
                if (r := scan(a, c, j, b))
            ),
        )
