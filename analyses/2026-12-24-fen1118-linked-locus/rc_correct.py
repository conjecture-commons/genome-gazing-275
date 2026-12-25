"""Locate the disputed base from the reads and translate the corrected epoxidase.

The reads say the GCA_963796685.1 assembly carries one base more than they do near
304,962-305,000. This finds where they put the deletion, applies it, and compares the
resulting protein with the full-length epoxidase of a sister bin, so the claim becomes
"the expected protein" rather than "a longer reading frame".
"""

import csv
import gzip
import re
from collections import Counter
from pathlib import Path

from Bio import Align, SeqIO
from Bio.Align import substitution_matrices
from Bio.Seq import Seq

ROOT = Path("results")
RC = ROOT / "readcheck"
CONTIG = "GCA_963796685.1|CAWCMR010000008.1"
LO, HI = 304400, 305900
WIN = (304940, 305010)

CS_OP = re.compile(r"([:*=+-])([0-9]+|[A-Za-z]+)")


def events(cs, tstart):
    pos = tstart
    for op, arg in CS_OP.findall(cs):
        if op == ":":
            pos += int(arg)
        elif op == "*":
            pos += 1
        elif op == "+":
            yield pos, "ins", arg
        elif op == "-":
            yield pos, "del", arg
            pos += len(arg)
        elif op == "=":
            pos += len(arg)


# Where do the reads put the missing base?
where = Counter()
with gzip.open(RC / "cache/ERR11594399.paf.gz", "rt") as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if f[5] != CONTIG or int(f[11]) < 20:
            continue
        ts, te = int(f[7]), int(f[8])
        if not (ts < WIN[0] and te > WIN[1]):
            continue
        cs = next((x[5:] for x in f[12:] if x.startswith("cs:Z:")), "")
        for pos, kind, arg in events(cs, ts):
            if kind == "del" and WIN[0] <= pos <= WIN[1]:
                where[(pos, arg)] += 1

print("deletion positions called by the reads (one-based target coordinate, base):")
for (pos, arg), n in where.most_common(8):
    print(f"  {pos + 1:,}  delete '{arg}'  in {n} reads")

if not where:
    raise SystemExit("no deletions found in the window")
(best_pos, best_base), best_n = where.most_common(1)[0]

with gzip.open(ROOT / "fen-history/cache/GCA_963796685.1.fna.gz", "rt") as fh:
    contig = str(next(r.seq for r in SeqIO.parse(fh, "fasta")
                      if r.id == CONTIG.split("|")[1]))

print(f"\nassembly around {best_pos + 1:,}:")
print(f"  ...{contig[best_pos - 15:best_pos]}[{contig[best_pos]}]{contig[best_pos + 1:best_pos + 16]}...")

region = contig[LO - 1:HI]
i = best_pos - (LO - 1)
corrected = region[:i] + region[i + 1:]

best = None
for frame in (0, 1, 2):
    t = corrected[frame:]
    t = t[: len(t) - len(t) % 3]
    prot = str(Seq(t).translate())
    for run in prot.split("*"):
        if best is None or len(run) > len(best[1]):
            best = (frame, run)
frame, run = best
m = run.index("M") if "M" in run else 0
protein = run[m:]
print(f"\ncorrected reading: frame +{frame + 1}, {len(run)} codons, "
      f"{len(protein)} aa from the first methionine")

# The sister bin's full-length epoxidase, for comparison.
with gzip.open(ROOT / "fen-history/cache/GCA_963782545.1.fna.gz", "rt") as fh:
    sister = str(next(r.seq for r in SeqIO.parse(fh, "fasta")
                      if r.id == "CAWAKD010000002.1"))
ref = str(Seq(sister[497977 - 1:499335]).reverse_complement().translate()).rstrip("*")
print(f"sister epoxidase GCA_963782545.1 c1_448: {len(ref)} aa")

aligner = Align.PairwiseAligner(scoring="blastp")
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
aligner.mode = "local"
aln = aligner.align(protein, ref)[0]
a, b = aln[0], aln[1]
paired = sum(1 for x, y in zip(a, b) if x != "-" and y != "-")
ident = sum(1 for x, y in zip(a, b) if x == y and x != "-")
print(f"\ncorrected protein vs sister epoxidase: {ident}/{paired} = "
      f"{100 * ident / paired:.1f}% identity over {paired} paired residues")

rows = [{
    "contig": CONTIG,
    "disputed_position": best_pos + 1,
    "assembly_base": contig[best_pos],
    "reads_calling_deletion": best_n,
    "assembly_protein_aa": 260,
    "corrected_protein_aa": len(protein),
    "sister_protein_aa": len(ref),
    "identity_to_sister_pct": round(100 * ident / paired, 1),
    "paired_residues": paired,
}]
path = RC / "correction.tsv"
with path.open("w") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
print(f"\nwrote {path}")
