"""Fen-1118 comparative audit. Run in the conjecture directory."""

import csv
import gzip
import hashlib
import sys
import zipfile
from pathlib import Path

import pyhmmer as hm
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices

sys.path.insert(
    0, str(Path("contrib/analyses/2026-12-20-reference-u32-association").resolve())
)
from screen import digitize, label, proteins

root = Path("results/fen1118")
cache = root / "cache"
cache.mkdir(exist_ok=True)
a = "GCA_964491625.1"
b = "GCA_964616265.1"
files = {a: Path("results/u32-audit/genomes") / (a + ".fna.gz")}
with zipfile.ZipFile(root / "relatives.zip") as z:
    for line in z.read("md5sum.txt").decode().splitlines():
        md, name = line.split()
        if name.endswith(".fna"):
            data = z.read(name)
            assert hashlib.md5(data).hexdigest() == md
            acc = name.split("/")[2]
            files[acc] = cache / (acc + ".fna.gz")
            files[acc].write_bytes(gzip.compress(data, mtime=0))


def save(name, rows):
    with (root / name).open("w") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


seed = next(
    str(r.seq)
    for r in SeqIO.parse(
        "results/u32-next/cache/proteomes/GCA_963677705.1.faa", "fasta"
    )
    if r.id.endswith("|c0_3633")
)
profiles = []
for pf in ["PF13243", "PF08491"]:
    with hm.plan7.HMMFile("results/u32-audit/references/" + pf + ".hmm") as f:
        profiles.append(f.read())
flanks = []
rows = []
seqs = {}
genomes = {}
for acc, path in files.items():
    with gzip.open(path, "rt") as f:
        genomes[acc] = {
            r.id: str(r.seq) for r in SeqIO.parse(f, "fasta") if len(r.seq) > 500
        }
    raw, coords = proteins(path)
    targets = [digitize(k, s) for k, s in raw.items()]
    if acc == a:
        seeds = [
            digitize(k, s) for k, s in raw.items() if k.startswith(("c107_", "c145_"))
        ]
    else:
        for matches in hm.phmmer(seeds, targets, cpus=3, E=1e-10):
            q = label(matches.query.name)
            for h in matches:
                if not h.reported:
                    continue
                k = label(h.name)
                contig, start, end, strand, size = coords[k]
                flanks.append(
                    {
                        "acc": acc,
                        "anchor": q,
                        "hit": k,
                        "bits": round(h.score, 1),
                        "evalue": h.evalue,
                        "contig": contig,
                        "start": start,
                        "end": end,
                        "strand": strand,
                        "bp": size,
                    }
                )
                break
    results = [
        next(hm.phmmer([digitize("U", seed)], targets, cpus=1, Z=1000000, E=100)),
        *hm.hmmsearch(profiles, targets, cpus=1, E=1e-5),
    ]
    for kind, res, threshold in zip(["U", "OSC", "SE"], results, [450, 100, 30]):
        for hit in res:
            if not hit.reported or hit.score < threshold:
                continue
            key = label(hit.name)
            protein = raw[key]
            contig, start, end, strand, size = coords[key]
            seqs[acc, key] = protein
            rows.append(
                {
                    "acc": acc,
                    "kind": kind,
                    "gene": key,
                    "bits": round(hit.score, 2),
                    "aa": len(protein),
                    "DCTAE": int("DCTAE" in protein),
                    "contig": contig,
                    "start": start,
                    "end": end,
                    "strand": strand,
                    "bp": size,
                    "N": genomes[acc][contig].count("N"),
                }
            )
save("flanks.tsv", flanks)
save("genes.tsv", rows)
aligner = Align.PairwiseAligner(
    mode="local",
    substitution_matrix=substitution_matrices.load("BLOSUM62"),
    open_gap_score=-11,
    extend_gap_score=-1,
)
pairs = []
for ref in rows:
    if ref["acc"] != a:
        continue
    for r in rows:
        if r["kind"] != ref["kind"] or r["acc"] == a:
            continue
        x, y = [seqs[t["acc"], t["gene"]] for t in [ref, r]]
        aln = aligner.align(x, y)[0]
        c = aln.counts()
        n = c.identities + c.mismatches
        pairs.append(
            {
                "kind": r["kind"],
                "reference": ref["gene"],
                "acc": r["acc"],
                "gene": r["gene"],
                "paired": n,
                "identical": c.identities,
                "identity": round(100 * c.identities / n, 2),
                "ref_aa": len(x),
                "query_aa": len(y),
            }
        )
save("proteins.tsv", pairs)
with (cache / "joint.fa").open("w") as f:
    for acc in (a, b):
        for contig, dna in genomes[acc].items():
            print(">" + contig, dna, sep="\n", file=f)
