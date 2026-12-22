"""Recount the primary comparison and check the coordinates without downloading genomes."""

import csv
from collections import Counter
from pathlib import Path

B = Path(__file__).parent


def rows(name):
    with (B / name).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


panel = {x["acc"]: x for x in rows("panel.tsv")}
ann = {x["acc"]: x for x in rows("annotations.tsv") if x["status"] != "overlap"}
dual = {
    x["acc"]: x
    for x in rows("dual.tsv")
    if x["acc"] in panel
    and x["gene"] == panel[x["acc"]]["cyclase"]
    and int(x["DCTAE"])
    and float(x["OSC_score"]) >= 100
    and float(x["SE_score"]) >= 30
}
assert set(dual) == set(ann) == {a for a, x in panel.items() if x["fusion"] == "1"}
for a, x in dual.items():
    assert (
        int(x["SE_to"]) < int(x["OSC_from"])
        and x["internal_stop"] == x["ambiguous"] == "0"
    )
    assert x["meta_spans"] == "1" and ann[a]["status"] == panel[a]["annotation"]
    if x["close"] == "1":
        assert x["u_contig"] != x["contig"]
for group in ["1", "0"]:
    sub = [x for x in panel.values() if x["close"] == group]
    print(
        "close",
        group,
        "of",
        len(sub),
        "top pair",
        sum(int(x["top_pair"] or 0) for x in sub),
        "fusion",
        sum(x["acc"] in dual for x in sub),
    )
print(Counter(x["status"] for x in ann.values()))
missing = {x["acc"] for x in rows("family_check.tsv") if x["reported_PF01136"] == "0"}
assert missing == {a for a in dual if not panel[a]["family_bits"]}
print("No reported family hit", len(missing))
left, right = 409 * 3, (478 - 1) * 3
reads = rows("junction.tsv")
good = [
    r
    for r in reads
    if r["cigar"] == str(int(r["end"]) - int(r["start"])) + "M" and int(r["mapq"]) >= 30
]


def span(i, j):
    return [r for r in good if int(r["start"]) <= i - 25 and int(r["end"]) >= j + 25]


for key in ["spot", "start"]:
    depth = [len({r[key] for r in span(i, i)}) for i in range(left, right + 1)]
    print(key, "minimum", min(depth), "midpoint", depth[len(depth) // 2])
print(
    "full interval", span(left, right), "gapped or low quality", len(reads) - len(good)
)
quality = rows("quality.tsv")
assert [int(x["offset"]) for x in quality] == list(range(left, right))
print(
    "minimum matching Q20 spots",
    min(int(x["agree_q20"]) for x in quality),
    "differing Q20 spot-base calls",
    sum(int(x["disagree_q20"]) for x in quality),
)
