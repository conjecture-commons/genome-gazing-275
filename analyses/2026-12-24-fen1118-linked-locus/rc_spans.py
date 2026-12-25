"""Count reads spanning each linked locus and its controls, and read the frame break.

Input: results/readcheck/cache/<run>.paf.gz from rc_map.sh, and intervals.tsv from
rc_targets.py. Output: results/readcheck/spans.tsv and indel.tsv.

A spanning read is one primary alignment whose target range covers a whole interval
with a margin at both ends, so a single molecule carries everything in it. Control
intervals of the same length on the same contig give the baseline: without them a
spanning count says nothing about whether the locus is unusual.
"""

import csv
import gzip
import re
from collections import defaultdict
from pathlib import Path

ROOT = Path("results/readcheck")
MARGIN = 500
MIN_IDENT = 0.80
MIN_MAPQ = 20

# The window the epoxidase frame break sits in, from the protein alignments
# (blocks meeting near 304,962) and the ORF scan (restored by one fewer base by 305,000).
INDEL_CONTIG = "GCA_963796685.1|CAWCMR010000008.1"
INDEL_LO, INDEL_HI = 304940, 305010

intervals = list(csv.DictReader((ROOT / "intervals.tsv").open(), delimiter="\t"))
by_run = defaultdict(list)
for iv in intervals:
    by_run[iv["run"]].append(iv)

CS_OP = re.compile(r"([:*=+-])([0-9]+|[A-Za-z]+)")


def cs_events(cs, tstart):
    """Yield (target_position, kind, length) for each indel in a cs string."""
    pos = tstart
    for op, arg in CS_OP.findall(cs):
        if op == ":":
            pos += int(arg)
        elif op == "*":
            pos += 1
        elif op == "+":            # extra bases in the read, absent from the assembly
            yield pos, "ins", len(arg)
        elif op == "-":            # bases in the assembly, absent from the read
            yield pos, "del", len(arg)
            pos += len(arg)
        elif op == "=":
            pos += len(arg)


spans, indel = [], []

for run, ivs in sorted(by_run.items()):
    paf = ROOT / "cache" / f"{run}.paf.gz"
    if not paf.exists():
        print(f"  {run}: no alignments yet, skipping")
        continue

    stat = {(iv["acc"], iv["name"]): dict(spanning=0, overlapping=0, lens=[])
            for iv in ivs}
    cov = defaultdict(int)
    wanted = defaultdict(list)
    for iv in ivs:
        wanted[f'{iv["acc"]}|{iv["contig"]}'].append(iv)

    nread = 0
    ind = dict(reads=0, deletion=0, insertion=0, matches=0, net=[])

    with gzip.open(paf, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            tname, tstart, tend, mapq = f[5], int(f[7]), int(f[8]), int(f[11])
            nmatch, blocklen = int(f[9]), int(f[10])
            if tname not in wanted or mapq < MIN_MAPQ:
                continue
            if blocklen == 0 or nmatch / blocklen < MIN_IDENT:
                continue
            nread += 1
            for iv in wanted[tname]:
                lo, hi = int(iv["start"]), int(iv["end"])
                k = (iv["acc"], iv["name"])
                if tend > lo - 1 and tstart < hi:
                    stat[k]["overlapping"] += 1
                    for p in range(max(tstart, lo - 1), min(tend, hi)):
                        cov[(iv["acc"], iv["name"], p)] += 1
                if tstart <= lo - 1 - MARGIN and tend >= hi + MARGIN:
                    stat[k]["spanning"] += 1
                    stat[k]["lens"].append(tend - tstart)

            if tname == INDEL_CONTIG and tstart < INDEL_LO and tend > INDEL_HI:
                ind["reads"] += 1
                cs = next((x[5:] for x in f[12:] if x.startswith("cs:Z:")), "")
                ev = [(p, k, n) for p, k, n in cs_events(cs, tstart)
                      if INDEL_LO <= p <= INDEL_HI]
                net = sum(n for _, k, n in ev if k == "ins") - \
                      sum(n for _, k, n in ev if k == "del")
                ind["net"].append(net)
                if any(k == "del" for _, k, _ in ev):
                    ind["deletion"] += 1
                elif any(k == "ins" for _, k, _ in ev):
                    ind["insertion"] += 1
                else:
                    ind["matches"] += 1

    print(f"{run}: {nread} alignments passed filters")

    for iv in ivs:
        k = (iv["acc"], iv["name"])
        s = stat[k]
        lo, hi = int(iv["start"]), int(iv["end"])
        prof = [cov.get((iv["acc"], iv["name"], p), 0) for p in range(lo - 1, hi)]
        prof.sort()
        spans.append({
            "sample": iv["sample"], "run": run, "acc": iv["acc"],
            "kind": iv["kind"], "name": iv["name"],
            "start": lo, "end": hi, "span_bp": iv["span_bp"],
            "spanning_reads": s["spanning"],
            "overlapping_reads": s["overlapping"],
            "median_spanning_len": (s["lens"] and sorted(s["lens"])[len(s["lens"]) // 2]) or 0,
            "max_spanning_len": max(s["lens"]) if s["lens"] else 0,
            "min_depth": prof[0] if prof else 0,
            "median_depth": prof[len(prof) // 2] if prof else 0,
            "bases_at_zero": sum(1 for x in prof if x == 0),
        })

    if ind["reads"]:
        net = sorted(ind["net"])
        indel.append({
            "run": run, "contig": INDEL_CONTIG,
            "window_start": INDEL_LO, "window_end": INDEL_HI,
            "reads_spanning_window": ind["reads"],
            "reads_matching_assembly": ind["matches"],
            "reads_missing_a_base": ind["deletion"],
            "reads_with_an_extra_base": ind["insertion"],
            "median_net_length_difference": net[len(net) // 2] if net else 0,
        })

for name, out in (("spans", spans), ("indel", indel)):
    if not out:
        continue
    path = ROOT / f"{name}.tsv"
    with path.open("w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    print(f"\nwrote {path}")

if spans:
    print("\n  acc                name      span   spanning  overlapping  median_depth  zero")
    for r in spans:
        print(f"  {r['acc']:<17} {r['name']:<9} {r['span_bp']:>5}  "
              f"{r['spanning_reads']:>8}  {r['overlapping_reads']:>11}  "
              f"{r['median_depth']:>12}  {r['bases_at_zero']:>4}")
if indel:
    print()
    for r in indel:
        print("  " + "  ".join(f"{k}={v}" for k, v in r.items()))
