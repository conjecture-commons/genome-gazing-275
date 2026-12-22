"""Audit published summaries and leaf sets with Biopython 1.89."""

import csv
from pathlib import Path

from Bio import Phylo, SeqIO

ROOT = Path(__file__).resolve().parent


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def by(p):
    return {r["acc"]: r for r in read(p)}


def verify_table(p, rows):
    assert [
        {k: "" if v is None else str(v) for k, v in r.items()} for r in rows
    ] == read(p), p


if __name__ == "__main__":
    hits = {r["gene"] for r in read(ROOT / "screen.tsv") if float(r["danish"]) >= 60}
    links = by(ROOT / "linkage.tsv")
    assert hits == {k + "_" + v["cyclase"] for k, v in links.items()}
    hashes = {r["id"]: r["sha256"] for r in read(ROOT / "unique.tsv")}
    assert set(hashes) == hits and len(hits) == 9 and len(set(hashes.values())) == 8
    assert all(
        float(v["score"]) >= 450
        and not any(v[p] for p in ("PF08491", "PF01817", "PF00793"))
        for v in links.values()
    )
    assert sum(v["gap"] in ("1", "2") for v in links.values()) == 8
    assert [v["edge"] for v in links.values() if not v["gap"]] == ["1"]
    inputs = read(ROOT / "trees/inputs.tsv")
    for p in sorted(ROOT.rglob("*.treefile")):
        t = Phylo.read(p, "newick")
        names = {x.name for x in t.get_terminals()}
        aln = list(SeqIO.parse(p.with_suffix(".faa"), "fasta"))
        assert len(names) == len(t.get_terminals()) == len(aln)
        assert names == {r.id for r in aln} and len({len(r.seq) for r in aln}) == 1
        if p.parent != ROOT:
            assert names == {r["acc"] for r in inputs if r["family"] == p.stem}
        if p.stem in ("broad", "pass"):
            focal = names & hits
            assert len(focal) == 8 and {hashes[k] for k in focal} == set(
                hashes.values()
            )
            rows = []
            for node in t.get_nonterminals():
                group = {v.name for v in node.get_terminals()}
                for side in (group, names - group):
                    if focal <= side and len(side) <= len(names) / 2:
                        rows.append(
                            (len(side), node.confidence, ",".join(sorted(side - focal)))
                        )
            assert sorted(rows) == sorted(
                (int(x["n"]), int(x["support"]), x["others"])
                for x in read(ROOT / "splits.tsv")
                if x["panel"] == p.stem
            )
            assert (8, 100, "") in rows
        print(p.stem, len(names), "tips", len(aln[0].seq), "columns")
