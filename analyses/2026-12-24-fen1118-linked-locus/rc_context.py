"""Inspect the sequence around the predicted epoxidase frameshift in GCA_963796685.1.

The five independent epoxidase queries all align to CAWCMR010000008.1 in two blocks,
roughly 304457-304966 and 304962-305805, in different reading frames. Print the local
sequence, look for homopolymer runs that could explain a one-base indel, and report
where stop codons fall in each frame across the interval.
"""

import gzip
import re
from pathlib import Path

from Bio.Seq import Seq
from Bio import SeqIO

ROOT = Path("results")
ASM = ROOT / "fen-history/cache/GCA_963796685.1.fna.gz"
CONTIG = "CAWCMR010000008.1"
JUNCTION = 304962          # one-based, where the two alignment blocks meet
LO, HI = 304400, 305900    # the putative full-length epoxidase, one-based inclusive

with gzip.open(ASM, "rt") as fh:
    seq = next(r.seq for r in SeqIO.parse(fh, "fasta") if r.id == CONTIG)
print(f"{CONTIG}: {len(seq):,} bases")

region = str(seq[LO - 1:HI])
print(f"region {LO:,}-{HI:,} ({len(region)} bases)\n")

# Local context around the junction.
w = 45
a, b = JUNCTION - 1 - w, JUNCTION - 1 + w
print(f"context {JUNCTION-w:,}-{JUNCTION+w:,}, junction marked |")
print("  " + str(seq[a:JUNCTION - 1]) + "|" + str(seq[JUNCTION - 1:b]))

# Homopolymer runs of 4+ within 30 bases of the junction: the nanopore failure mode.
print("\nhomopolymer runs of 4 or more within 30 bases of the junction:")
near = str(seq[JUNCTION - 1 - 30:JUNCTION - 1 + 30])
found = False
for m in re.finditer(r"(A{4,}|C{4,}|G{4,}|T{4,})", near):
    pos = JUNCTION - 30 + m.start()
    print(f"  {m.group()[0]} x {len(m.group())} at {pos:,}-{pos + len(m.group()) - 1:,}")
    found = True
if not found:
    print("  none")

# Stop codons per frame across the region, on the plus strand.
print("\nstop codons per frame across the region (plus strand):")
for frame in (0, 1, 2):
    prot = str(Seq(region[frame:len(region) - (len(region) - frame) % 3]).translate())
    stops = [LO + frame + 3 * i for i, c in enumerate(prot) if c == "*"]
    near_j = [s for s in stops if LO < s < HI]
    print(f"  frame +{frame + 1}: {len(near_j)} stops; first three {near_j[:3]}")

# What a one-base insertion or deletion at the junction would do to the reading.
print("\neffect of a single-base edit at the junction on the open reading frame:")
for label, edited in (
    ("as assembled", region),
    ("delete 1 base", region[: JUNCTION - LO] + region[JUNCTION - LO + 1:]),
    ("insert 1 base", region[: JUNCTION - LO] + "A" + region[JUNCTION - LO:]),
):
    best = 0
    for frame in (0, 1, 2):
        s = edited[frame:]
        s = s[: len(s) - len(s) % 3]
        prot = str(Seq(s).translate())
        for run in prot.split("*"):
            best = max(best, len(run))
    print(f"  {label:<14} longest uninterrupted reading: {best} codons")
