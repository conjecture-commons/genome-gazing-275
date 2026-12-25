"""Verify local coding order and strand calls independently of assignment by rank."""

import csv
from concurrent.futures import ProcessPoolExecutor

from fen_panel import cache, proteins, root

selected = {
    "GCA_963824555.1": ("c0", 316, 326),
    "GCA_963782545.1": ("c1", 445, 455),
    "GCA_963796685.1": ("c7", 266, 276),
    "GCA_003136095.1": ("c70", 1, 10),
    "GCA_964616265.1": ("c243", 1, 6),
    "GCA_964491625.1": ("c145", 10, 14),
    "GCA_963849735.1": ("c48", 113, 116),
}
cl = {g: q for q, g in (l.split() for l in (cache / "core_cluster.tsv").open())}


def call(a):
    c, lo, hi = selected[a]
    raw, coords = proteins(cache / (a + ".fna.gz"))
    result = []
    for j in range(lo, hi + 1):
        k = c + "_" + str(j)
        if k not in raw:
            continue
        result.append(([a, k, *coords[k], len(raw[k]), cl[a + "|" + k]], raw[k]))
    return result


if __name__ == "__main__":
    with (
        ProcessPoolExecutor(7) as pool,
        (root / "windows.tsv").open("w") as f,
        (cache / "windows.faa").open("w") as p,
    ):
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(
            ["acc", "gene", "contig", "start", "end", "strand", "bp", "aa", "cluster"]
        )
        for records in pool.map(call, selected):
            for r, s in records:
                w.writerow(r)
                print(">" + r[0] + "|" + r[1], s, sep="\n", file=p)
