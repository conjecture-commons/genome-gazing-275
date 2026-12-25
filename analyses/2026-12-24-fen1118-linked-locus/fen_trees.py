import csv
import subprocess
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pyfamsa
from Bio import SeqIO
from fen_panel import cache, ids, root

exe = next(Path("results/u32-next/cache").glob("iqtree-*/bin/iqtree2"))
raw = {r.id: str(r.seq) for r in SeqIO.parse(cache / "all.faa", "fasta")}
hits = [
    r
    for r in csv.DictReader((root / "hits.tsv").open(), delimiter="\t")
    if r["pass"] == "1"
]
groups = defaultdict(dict)
exclude = set()
for r in hits:
    a = r["acc"]
    exclude.add((a, r["gene"].split("_")[0]))
    if r["kind"] == "OSC" and int(r["aa"]) < 550:
        continue
    if r["kind"] == "SE" and int(r["aa"]) < 400:
        continue
    assert a not in groups[r["kind"]]
    groups[r["kind"]][a] = raw[a + "|" + r["gene"]]


def align(d):
    msa = pyfamsa.Aligner(threads=1).align(
        [pyfamsa.Sequence(k.encode(), v.encode()) for k, v in sorted(d.items())]
    )
    m = {r.id.decode(): r.sequence.decode() for r in msa}
    keep = [
        i for i, col in enumerate(zip(*m.values())) if col.count("-") <= len(m) * 0.2
    ]
    return {k: "".join(s[i] for i in keep) for k, s in m.items()}


def tree(k, d):
    path = root / (k + ".faa")
    with path.open("w") as f:
        for a, s in sorted(d.items()):
            print(">" + a, s, sep="\n", file=f)
    print(k, len(d), len(next(iter(d.values()))), flush=True)
    with (cache / (k + ".log")).open("w") as out:
        subprocess.run(
            [
                str(exe),
                "-s",
                str(path),
                "-m",
                "LG+G4",
                "-B",
                "1000",
                "-T",
                "2",
                "-seed",
                "275",
                "-redo",
            ],
            stdout=out,
            stderr=subprocess.STDOUT,
            check=True,
        )


if __name__ == "__main__":
    jobs = {k: align(d) for k, d in groups.items()}
    se = dict(groups["SE"])
    for r in SeqIO.parse("results/u32-next/trees/SE.faa", "fasta"):
        if r.id not in ids:
            se[r.id] = str(r.seq).replace("-", "")
    jobs["SEwide"] = align(se)
    clusters = defaultdict(list)
    for line in (cache / "core_cluster.tsv").open():
        q, s = line.split()
        clusters[q].append(s)
    data = {a: "" for a in ids}
    markers = []
    for q, g in sorted(clusters.items(), key=lambda item: (-len(item[1]), item[0])):
        if len(g) < 25:
            break
        d = {s.split("|")[0]: raw[s] for s in g}
        if len(g) != len(d) or min(map(len, d.values())) < 90:
            continue
        if any((s.split("|")[0], s.split("|")[1].split("_")[0]) in exclude for s in g):
            continue
        m = align(d)
        n = len(next(iter(m.values())))
        if n < 100:
            continue
        markers.append([q, len(g), n, ",".join(sorted(g))])
        for a in ids:
            data[a] += m.get(a, "-" * n)
        if len(markers) == 50:
            break
    with (root / "markers.tsv").open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["rep", "n", "sites", "members"])
        w.writerows(markers)
    jobs["core"] = data
    with ThreadPoolExecutor(5) as p:
        list(p.map(lambda k: tree(k, jobs[k]), jobs))
