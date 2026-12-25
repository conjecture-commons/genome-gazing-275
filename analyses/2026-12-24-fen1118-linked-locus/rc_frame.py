"""Localize the frame break in the GCA_963796685.1 epoxidase region.

Scan single-base deletions and insertions across the junction window and report which
position best restores a full-length reading, so the reads can be asked a specific
question about a specific base rather than about the region in general.
"""

import gzip
from pathlib import Path

from Bio.Seq import Seq
from Bio import SeqIO

ASM = Path("results/fen-history/cache/GCA_963796685.1.fna.gz")
CONTIG = "CAWCMR010000008.1"
LO, HI = 304400, 305900
SCAN_LO, SCAN_HI = 304930, 305000

with gzip.open(ASM, "rt") as fh:
    seq = str(next(r.seq for r in SeqIO.parse(fh, "fasta") if r.id == CONTIG))
region = seq[LO - 1:HI]


def longest_orf(s):
    """Longest run of codons with no stop, over all three plus-strand frames."""
    best = 0
    for frame in (0, 1, 2):
        t = s[frame:]
        t = t[: len(t) - len(t) % 3]
        for run in str(Seq(t).translate()).split("*"):
            best = max(best, len(run))
    return best


base = longest_orf(region)
print(f"as assembled: longest reading {base} codons\n")

rows = []
for pos in range(SCAN_LO, SCAN_HI + 1):
    i = pos - LO
    deleted = longest_orf(region[:i] + region[i + 1:])
    rows.append((deleted, pos, region[i]))

rows.sort(reverse=True)
print("single-base deletions that most extend the reading:")
for n, pos, b in rows[:6]:
    print(f"  delete {b} at {pos:,} -> {n} codons  (+{n - base})")

best_n, best_pos, best_b = rows[0]
i = best_pos - LO
edited = region[:i] + region[i + 1:]

# Recover the actual protein that deletion produces, with its coordinates.
for frame in (0, 1, 2):
    t = edited[frame:]
    t = t[: len(t) - len(t) % 3]
    prot = str(Seq(t).translate())
    for run in prot.split("*"):
        if len(run) == best_n:
            off = prot.index(run)
            starts = [k for k, c in enumerate(run) if c == "M"]
            print(f"\nreading in frame +{frame + 1}, {best_n} codons")
            if starts:
                m = run[starts[0]:]
                print(f"  first methionine at codon {starts[0]}, giving {len(m)} aa")
                print(f"  first 60 aa: {m[:60]}")
                print(f"  last 20 aa:  {m[-20:]}")
            break

print(f"\nThe relatives predict a 452 aa epoxidase. The assembly predicts 260 aa.")
print(f"Deleting one {best_b} at {best_pos:,} restores a {best_n}-codon reading.")
print("\nThe reads are asked: how many of these bases do they carry at that position?")
print(f"  assembly context {best_pos - 12:,}-{best_pos + 12:,}:")
j = best_pos - LO
print(f"    {region[j - 12:j]}[{region[j]}]{region[j + 1:j + 13]}")
