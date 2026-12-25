"""Cross-check cluster calls, tree splits and ascertainment."""

import csv
import gzip
from collections import Counter
from pathlib import Path

import pyrodigal
from Bio import Phylo, SeqIO

root = Path("results/fen-history")


def read(name):
    with (root / name).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(name, fields, rows):
    with (root / name).open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(fields.split())
        w.writerows(rows)


panel = read("panel.tsv")
assert len(panel) == 31 and sum(r["tax"].startswith("Fen-1118 ") for r in panel) == 16
original = {r["accession"] for r in read("../all.tsv")}
triple = {r["acc"] for r in panel if r["triple"] == "1"}
assert len(triple) == 3 and not triple & original
assert {r["acc"] for r in read("neighbors.tsv") if r["family"] == "neighbor325"} == {
    r["acc"] for r in panel if r["SE"]
}
genes = read("hits.tsv")
audit = []
finder = pyrodigal.GeneFinder(meta=True)
for a in sorted(triple):
    h = [r for r in genes if r["acc"] == a and r["pass"] == "1"]
    assert len(h) == 3 and len({r["contig"] for r in h}) == 1
    with gzip.open(root / "cache" / (a + ".fna.gz"), "rt") as f:
        s = next(r.seq for r in SeqIO.parse(f, "fasta") if r.id == h[0]["contig"])
    calls = finder.find_genes(bytes(s))
    for r in h:
        x, y = int(r["start"]), int(r["end"])
        g = max(calls, key=lambda g: min(g.end, y) - max(g.begin, x))
        audit.append(
            [
                a,
                r["kind"],
                a in original,
                x,
                y,
                r["strand"],
                g.begin,
                g.end,
                g.strand,
                len(g.translate().rstrip("*")),
            ]
        )
save(
    "alternate.tsv",
    "acc kind in_original start end strand meta_start meta_end meta_strand meta_aa",
    audit,
)
pos = {r["acc"] for r in panel if r["SE"]}
sub = triple | {"GCA_964616265.1"}
checks = []
for p in sorted(root.glob("*.faa.contree")):
    k = p.name.split(".")[0]
    tree = Phylo.read(root / (k + ".faa.treefile"), "newick")
    tips = {t.name for t in tree.get_terminals()}
    assert tips == {r.id for r in SeqIO.parse(root / (k + ".faa"), "fasta")}
    for label, group in [("SE_hits", pos), ("Danish_triples_and_413", sub)]:
        wanted = group & tips
        if min(len(wanted), len(tips - wanted)) < 2:
            continue
        splits = []
        for n in tree.get_nonterminals():
            if n.confidence is None:
                continue
            side = {t.name for t in n.get_terminals()}
            other = tips - side
            if wanted in (side, other):
                splits.append(("exact", n.confidence, side))
            elif all([side & wanted, other & wanted, side - wanted, other - wanted]):
                splits.append(("conflicting", n.confidence, side))
        if not splits:
            continue
        rel, bs, side = max(splits, key=lambda x: x[1])
        checks.append(
            [
                k,
                len(tips),
                label,
                len(wanted),
                rel,
                bs,
                ",".join(sorted(wanted)),
                ",".join(sorted(side)),
            ]
        )
save(
    "splits.tsv",
    "tree tips target size relation UFBoot target_members one_side",
    checks,
)
stats = Counter((r["alignment"], r["most"]) for r in read("quartets.tsv"))
save("counts.tsv", "alignment pattern n", [[*k, v] for k, v in sorted(stats.items())])
