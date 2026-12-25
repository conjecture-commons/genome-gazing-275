"""Summarize unrooted splits and check the separate paralogs and flanks."""

import csv
import re
from pathlib import Path

from Bio import AlignIO, Phylo

root = Path("results/fen-gap")


def table(name):
    with (root / name).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


groups = {}
for r in table("family.tsv"):
    if float(r["E"]) <= 1e-5:
        groups.setdefault(r["group"], set()).add(r["gene"].split("|")[0])
assert len(groups["linked"]) == 7 and groups["linked"] <= groups["MFDlike"]
anchors = table("anchors.tsv")
with (root / "flanks.tsv").open("w") as f:
    print("left left_target right right_target".replace(" ", "\t"), file=f)
    for a, lo, hi in [
        ("963824555", 318, 325),
        ("963796685", 268, 275),
        ("963782545", 447, 453),
    ]:
        pairs = {
            int(r["query"].split("_")[-1]): (r["query"], r["target"])
            for r in anchors
            if a in r["query"] and "963723955" in r["target"]
        }
        assert not set(range(lo, hi + 1)) & pairs.keys()
        print(
            *pairs[max(i for i in pairs if i < lo)],
            *pairs[min(i for i in pairs if i > hi)],
            sep="\t",
            file=f,
        )
with (root / "supports.tsv").open("w") as f:
    print(
        "tree tips sites linked linked_plus_BAC linked_plus_BAC_plus_c15_25 SQS_SSL_branch composition_failures final_correlation".replace(
            " ", "\t"
        ),
        file=f,
    )
    for tag in ["wide", "strict", "focus", "simple"]:
        t = Phylo.read(root / (tag + ".faa.treefile"), "newick")
        tips = lambda n: frozenset(x.name for x in n.get_terminals())
        allnames = tips(t)
        splits = {
            s: n.confidence
            for n in t.get_nonterminals()
            if n.confidence is not None
            for s in (tips(n), allnames - tips(n))
        }
        linked = frozenset(x for x in allnames if x.startswith("linked_"))
        assert len(linked) == 7
        bac = linked | {"SQS_BAC08649"}
        extra = bac | {"other_GCA_963737265.1_c15_25"}
        family = (extra & allnames) | {
            x for x in allnames if x.startswith(("SQS_", "SSL"))
        }
        log = (root / "cache" / (tag + ".log")).read_text()
        print(
            tag,
            len(allnames),
            AlignIO.read(root / (tag + ".faa"), "fasta").get_alignment_length(),
            *[
                splits.get(g, "absent" if g <= allnames else "NA")
                for g in [linked, bac, extra, family]
            ],
            re.search(r"(\d+) sequences failed composition", log)[1],
            re.findall(r"frequencies: ([0-9.]+)", log)[-1],
            sep="\t",
            file=f,
        )
