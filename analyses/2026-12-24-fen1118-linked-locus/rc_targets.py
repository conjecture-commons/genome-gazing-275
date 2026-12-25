"""Write the interval table for the read check: the three loci plus matched controls.

A spanning-read count is only interpretable against a baseline, so each locus gets
control windows of the same length drawn from the same contig, placed away from the
locus and from contig ends. Controls answer: is this assembly's sequence generally
supported by single molecules of this length, or is the locus unusual?
"""

import csv
from pathlib import Path

ROOT = Path("results/readcheck")

LOCI = [
    # sample, run, accession, contig, contig_bp, U32, cyclase, epoxidase, strand
    ("MFD02416", "ERR11571143", "GCA_963782545.1", "CAWAKD010000002.1", 929060,
     (504852, 506207), (502795, 504855), (497977, 499335), "-1"),
    ("MFD05502", "ERR11594399", "GCA_963796685.1", "CAWCMR010000008.1", 844552,
     (297792, 299063), (299060, 301051), (305031, 305813), "1"),
    ("MFD05502", "ERR11594399", "GCA_963824555.1", "CAWGPW010000001.1", 349424,
     (324549, 325937), (325970, 327925), (331457, 332815), "1"),
]

rows = []
for sample, run, acc, contig, bp, u, osc, se, strand in LOCI:
    lo = min(u[0], osc[0], se[0])
    hi = max(u[1], osc[1], se[1])
    span = hi - lo + 1
    rows.append(dict(
        kind="locus", name="locus", sample=sample, run=run, acc=acc, contig=contig,
        contig_bp=bp, start=lo, end=hi, span_bp=span, strand=strand,
        u_start=u[0], u_end=u[1], osc_start=osc[0], osc_end=osc[1],
        se_start=se[0], se_end=se[1],
    ))

    # Controls of the same length, at even spacing, skipping the locus and a
    # 20 kb pad at each contig end so no control is edge-limited.
    pad = 20000
    usable_lo, usable_hi = pad, bp - pad - span
    n, placed, step = 4, 0, max(1, (usable_hi - usable_lo) // 5)
    pos = usable_lo
    while placed < n and pos < usable_hi:
        if not (pos < hi + 5000 and pos + span > lo - 5000):
            placed += 1
            rows.append(dict(
                kind="control", name=f"control{placed}", sample=sample, run=run,
                acc=acc, contig=contig, contig_bp=bp,
                start=pos, end=pos + span - 1, span_bp=span, strand=strand,
                u_start="", u_end="", osc_start="", osc_end="",
                se_start="", se_end="",
            ))
        pos += step

path = ROOT / "intervals.tsv"
with path.open("w") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

print(f"wrote {path}: {sum(r['kind'] == 'locus' for r in rows)} loci, "
      f"{sum(r['kind'] == 'control' for r in rows)} controls")
for r in rows:
    print(f"  {r['acc']} {r['name']:<9} {r['start']:>7,}-{r['end']:>7,}  {r['span_bp']} bp")
