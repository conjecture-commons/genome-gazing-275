"""Recalculate the wetland gene calls from NCBI assemblies and pinned profiles."""

import sys
from hashlib import sha256
from pathlib import Path

from check import ROOT as T
from check import read, verify_table

sys.path.insert(0, str(T.parent / "2026-12-20-reference-u32-association"))
from screen import SEED_GENE, digitize, gap, hm, label, proteins

D = Path(sys.argv[1])
seed, _ = proteins(D / "genomes/GCA_963677705.1.fna.gz")
q = seed[SEED_GENE]
digests = {r["id"]: r["sha256"] for r in read(T / "unique.tsv")}
rows = []
for x in read(T / "screen.tsv"):
    if float(x["danish"]) < 60:
        continue
    a, i, j = x["gene"].rsplit("_", 2)
    g = i + "_" + j
    raw, c = proteins(D / "genomes" / (a + ".fna.gz"))
    assert sha256(raw[g].encode()).hexdigest() == digests[x["gene"]]
    assert "DTTAE" in raw[g]
    t = [digitize(k, v) for k, v in raw.items()]
    hits = next(hm.phmmer([digitize("ref", q)], t, Z=1000000, E=100, cpus=1))
    k = label(hits[0].name)
    row = {
        "acc": a,
        "cyclase": g,
        "u32": k,
        "score": round(hits[0].score, 2),
        "gap": gap(k, g),
        "contig": c[g][0],
        "edge": min(c[g][1] - 1, c[g][4] - c[g][2]),
    }
    for pid in ["PF08491", "PF00793", "PF01817"]:
        with hm.plan7.HMMFile(D / "references" / (pid + ".hmm")) as f:
            h = next(hm.hmmsearch(f.read(), t, E=1e-5, cpus=1))
            row[pid] = ",".join(
                label(z.name)
                for z in h
                if z.reported
                and z.score >= 30
                and (pid == "PF08491" or gap(label(z.name), k) in range(7))
            )
    rows.append(row)
verify_table(T / "linkage.tsv", rows)
print("Nine cyclase digests and neighborhoods verified")
