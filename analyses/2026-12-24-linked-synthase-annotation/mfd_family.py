import csv
import gzip
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pyfamsa
import pyhmmer as hm
from Bio import SeqIO

root = Path("results/fen-gap")
cache = root / "cache"
base = Path("results/fen-history")
ref = {
    "P29704": "SQS",
    "P37268": "SQS",
    "Q9SDW9": "SQS",
    "Q6N3F1": "HpnC",
    "Q5NP67": "HpnC",
    "Q6N3F2": "HpnD",
    "H2VFR7": "HpnD",
    "G0Y287": "SSL2",
    "G0Y286": "SSL1",
    "O07854": "CrtM",
    "Q99R75": "CrtM",
    "D5KXJ0": "CrtB",
    "P21683": "CrtB",
    "P37269": "CrtB",
}
seq = {"SQS_BAC08649": str(SeqIO.read(root / "BAC08649.faa", "fasta").seq)}
with gzip.open("results/u32-next/cache/swiss.faa.gz", "rt") as f:
    for l in f:
        if l.startswith(">"):
            a = l.split("|")[1]
            k = ref[a] + "_" + a if a in ref else None
            if k:
                seq[k] = ""
        elif k:
            seq[k] += l.strip()
assert len(seq) == len(ref) + 1
with hm.plan7.HMMFile(root / "PF00494.hmm") as f:
    hmm = f.read()
with hm.easel.SequenceFile(
    base / "cache/all.faa", digital=True, alphabet=hmm.alphabet
) as f:
    targets = f.read_block()
res = next(hm.hmmsearch([hmm], targets, E=1e-3, cpus=5))
linked = {
    r["acc"] + "|" + r["gene"]
    for r in csv.DictReader((base / "neighbors.tsv").open(), delimiter="\t")
    if r["family"] == "neighbor325"
}
cl = {s: q for q, s in (l.split() for l in (base / "cache/core_cluster.tsv").open())}
other = cl["GCA_963723955.1|c8_151"]
rows = []
for h in res:
    if not h.reported:
        continue
    gene = h.name if isinstance(h.name, str) else h.name.decode()
    group = (
        "linked" if gene in linked else ("MFDlike" if cl[gene] == other else "other")
    )
    rows.append([gene, group, round(h.score, 2), h.evalue])
with (root / "family.tsv").open("w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["gene", "group", "bits", "E"])
    w.writerows(rows)
keys = {r[0]: r[1] for r in rows if r[3] <= 1e-5}
assert linked <= keys.keys()
with (cache / "candidates.faa").open("w") as f:
    for r in SeqIO.parse(base / "cache/all.faa", "fasta"):
        if r.id not in keys:
            continue
        name = keys[r.id] + "_" + r.id.replace("|", "_")
        print(">" + name, r.seq, sep="\n", file=f)
        if len(r.seq) >= 230:
            seq[name] = str(r.seq)


def fit(tag):
    records = {
        k: v
        for k, v in seq.items()
        if tag != "simple" or not k.startswith(("SSL", "Crt", "other_"))
    }
    aln = pyfamsa.Aligner(threads=1).align(
        [pyfamsa.Sequence(k.encode(), s.encode()) for k, s in sorted(records.items())]
    )
    m = {r.id.decode(): r.sequence.decode() for r in aln}
    keep = [
        i
        for i, col in enumerate(zip(*m.values()))
        if col.count("-") <= len(m) * (0.2 if tag == "strict" else 0.5)
    ]
    path = root / (tag + ".faa")
    with path.open("w") as f:
        for k, s in m.items():
            print(">" + k, "".join(s[i] for i in keep), sep="\n", file=f)
    with (cache / (tag + ".log")).open("w") as f:
        subprocess.run(
            [
                str(next(Path("results/u32-next/cache").glob("iqtree-*/bin/iqtree2"))),
                "-s",
                str(path),
                "-m",
                "LG+G4",
                "-B",
                "1000",
                "-seed",
                "275",
                "-T",
                "3",
                "-redo",
            ],
            stdout=f,
            stderr=subprocess.STDOUT,
            check=True,
        )


with (root / "untrimmed.faa").open("w") as f:
    for k, s in seq.items():
        print(">" + k, s, sep="\n", file=f)
with ThreadPoolExecutor(3) as pool:
    list(pool.map(fit, ["wide", "strict", "simple"]))
