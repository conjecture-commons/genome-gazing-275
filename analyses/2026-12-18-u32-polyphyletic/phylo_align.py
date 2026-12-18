"""Align with FAMSA and trim gappy columns."""
import os
from pyfamsa import Aligner, Sequence
D = os.environ.get("CONJ_SCRATCH", ".")
recs, h, buf = [], None, []
for line in open(f"{D}/out/phylo_input.faa"):
    if line.startswith(">"):
        if h: recs.append((h, "".join(buf)))
        h = line[1:].strip(); buf = []
    else: buf.append(line.strip())
if h: recs.append((h, "".join(buf)))
print(f"aligning {len(recs)} sequences")
al = Aligner(guide_tree="upgma", threads=16).align(
    [Sequence(n.encode(), s.replace("*", "").encode()) for n, s in recs])
aln = [(s.id.decode(), s.sequence.decode()) for s in al]
L = len(aln[0][1])
print(f"alignment length {L}")
# keep columns present in >=35% of sequences
keep = [i for i in range(L)
        if sum(1 for _, s in aln if s[i] != "-") >= 0.35 * len(aln)]
print(f"columns kept after gap trim: {len(keep)}")
with open(f"{D}/out/phylo_trimmed.faa", "w") as fh:
    for n, s in aln:
        fh.write(f">{n}\n{''.join(s[i] for i in keep)}\n")
print("wrote phylo_trimmed.faa")
