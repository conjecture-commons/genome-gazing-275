"""Map families around each SE locus and the homologous flanks."""

import csv
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor

from fen_trees import align, cache, raw, root, tree

clusters = {}
for l in (cache / "core_cluster.tsv").open():
    q, g = l.split()
    clusters[g] = q
anchors = {
    "flank322": "GCA_963824555.1|c0_322",
    "flank323": "GCA_963824555.1|c0_323",
    "neighbor325": "GCA_963824555.1|c0_325",
    "other": "GCA_003136095.1|c70_3",
}
keys = {clusters[v]: k for k, v in anchors.items()}
groups = defaultdict(dict)
with (root / "neighbors.tsv").open("w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["family", "acc", "gene", "aa"])
    for g, q in sorted(clusters.items()):
        if q not in keys:
            continue
        a, k = g.split("|")
        name = keys[q]
        assert a not in groups[name]
        groups[name][a] = raw[g]
        w.writerow([name, a, k, len(raw[g])])
with (cache / "window.faa").open("w") as f:
    for g, s in raw.items():
        if g.startswith("GCA_963824555.1|c0_") and 316 <= int(g.split("_")[-1]) <= 326:
            print(">" + g, s, sep="\n", file=f)
with ThreadPoolExecutor(3) as pool:
    list(
        pool.map(
            lambda k: tree(k, align(groups[k])), ["flank322", "flank323", "neighbor325"]
        )
    )
