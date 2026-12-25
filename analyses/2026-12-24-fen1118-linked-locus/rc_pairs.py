"""Count single molecules that carry each pair of the three genes.

Spanning the whole 8 kb locus is a high bar: the libraries have mean read lengths near
3.7 and 5.4 kb, so most molecules cannot reach end to end however correct the assembly
is, and the control windows show that. The question an assembly error would actually
answer differently is whether one molecule carries two adjacent genes at once.

A read counts for a pair if it overlaps at least MIN_IN bases of each gene, so the
molecule demonstrably covers both rather than merely reaching between them.
"""

import csv
import gzip
from collections import defaultdict
from pathlib import Path

ROOT = Path("results/readcheck")
MIN_IN = 150
MIN_IDENT = 0.80
MIN_MAPQ = 20

rows = [r for r in csv.DictReader((ROOT / "intervals.tsv").open(), delimiter="\t")
        if r["kind"] == "locus"]
by_run = defaultdict(list)
for r in rows:
    by_run[r["run"]].append(r)

out = []
for run, loci in sorted(by_run.items()):
    paf = ROOT / "cache" / f"{run}.paf.gz"
    if not paf.exists():
        print(f"  {run}: no alignments yet, skipping")
        continue

    genes = {}
    for r in loci:
        key = f'{r["acc"]}|{r["contig"]}'
        genes[key] = (r["acc"], {
            "U32": (int(r["u_start"]), int(r["u_end"])),
            "cyclase": (int(r["osc_start"]), int(r["osc_end"])),
            "epoxidase": (int(r["se_start"]), int(r["se_end"])),
        })

    hits = defaultdict(set)      # (acc, gene) -> read names
    nalign = 0
    with gzip.open(paf, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            tname, tstart, tend, mapq = f[5], int(f[7]), int(f[8]), int(f[11])
            nmatch, blocklen = int(f[9]), int(f[10])
            if tname not in genes or mapq < MIN_MAPQ:
                continue
            if blocklen == 0 or nmatch / blocklen < MIN_IDENT:
                continue
            nalign += 1
            acc, gg = genes[tname]
            for gname, (gs, ge) in gg.items():
                if min(tend, ge) - max(tstart, gs - 1) >= MIN_IN:
                    hits[(acc, gname)].add(f[0])

    for acc, gg in {v[0]: v[1] for v in genes.values()}.items():
        names = list(gg)
        singles = {g: len(hits[(acc, g)]) for g in names}
        for i in range(len(names)):
            for j in range(i + 1, len(names)):
                a, b = names[i], names[j]
                both = hits[(acc, a)] & hits[(acc, b)]
                out.append({
                    "run": run, "acc": acc, "pair": f"{a}+{b}",
                    "gap_bp": max(0, max(gg[a][0], gg[b][0]) - min(gg[a][1], gg[b][1])),
                    "reads_on_first": singles[a],
                    "reads_on_second": singles[b],
                    "reads_on_both": len(both),
                })
        out.append({
            "run": run, "acc": acc, "pair": "all three",
            "gap_bp": "",
            "reads_on_first": "", "reads_on_second": "",
            "reads_on_both": len(hits[(acc, names[0])] & hits[(acc, names[1])]
                                 & hits[(acc, names[2])]),
        })
    print(f"{run}: {nalign} alignments on locus contigs")

if out:
    path = ROOT / "pairs.tsv"
    with path.open("w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    print(f"\nwrote {path}\n")
    print("  acc                pair                    gap    first  second   both")
    for r in out:
        print(f"  {r['acc']:<17} {r['pair']:<22} {str(r['gap_bp']):>5}  "
              f"{str(r['reads_on_first']):>6} {str(r['reads_on_second']):>7} "
              f"{str(r['reads_on_both']):>6}")
