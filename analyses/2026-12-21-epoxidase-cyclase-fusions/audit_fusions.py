"""Audit the best-hit fusions and other dual hits in the fixed species panel."""

import csv
import gzip
import hashlib
import sys
from pathlib import Path

import pyhmmer as hm
import pyrodigal
from Bio import SeqIO

A = Path(sys.argv[1])
D = Path(sys.argv[2])
F = Path(sys.argv[3])
F.mkdir(exist_ok=True)
sys.path.insert(0, str(A))
from screen import digitize


def read(p):
    with p.open() as h:
        return list(csv.DictReader(h, delimiter="\t"))


def save(file, data):
    with (F / file).open("w") as h:
        w = csv.DictWriter(
            h, fieldnames=list(data[0]), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(data)


panel = {r["acc"]: r for r in read(A / "panel.tsv")}
calls = read(A / "calls.tsv")
assert len(calls) == len(panel) == 225
hmms = []
for code in ["PF08491", "PF13243"]:
    with hm.plan7.HMMFile(D / "references" / (code + ".hmm")) as h:
        hmms.append(h.read())
meta = pyrodigal.GeneFinder(meta=True)
rows = []
for r in calls:
    a = r["acc"]
    p = panel[a]
    genes = read(D / "predicted" / (a + ".tsv"))
    dual = [
        g for g in genes if {"SE", "SQHop_cyclase_C"} <= set(g["domains"].split(","))
    ]
    top = r["se"] == "1" and r["se_gene"] == r["cyclase_gene"]
    if top:
        assert any(g["gene"] == r["se_gene"] for g in dual)
    if not dual:
        continue
    path = D / "genomes" / (a + ".fna.gz")
    with gzip.open(path, "rb") as h:
        assert hashlib.sha256(h.read()).hexdigest() == p["genome_sha256"]
    with gzip.open(path, "rt") as h:
        seqs = {
            x.id: x.seq
            for x in SeqIO.parse(h, "fasta")
            if x.id in {g["contig"] for g in dual}
        }
    for g in dual:
        s = seqs[g["contig"]]
        l, b, t = map(int, (g["start"], g["end"], g["strand"]))
        dna = s[l - 1 : b]
        if t < 0:
            dna = dna.reverse_complement()
        aa = str(dna.translate(table=11)).rstrip("*")
        matching = [
            v
            for v in meta.find_genes(bytes(s))
            if v.strand == t and v.begin <= l + 120 and v.end >= b - 120
        ]
        d = dict(
            acc=a,
            genus=p["genus"],
            project=p["project"],
            source=p["category"],
            top=int(top and g["gene"] == r["se_gene"]),
            u32_bits=r["u_bits"],
            close=int(float(r["u_bits"]) >= 450),
            u_contig=next((x["contig"] for x in genes if x["gene"] == r["u_gene"]), ""),
            **g,
            aa=len(aa),
            ambiguous=sum(x not in "ACGT" for x in str(dna)),
            internal_stop=aa.count("*"),
            start_codon=str(dna[:3]),
            stop_codon=str(dna[-3:]),
            edge=min(l - 1, len(s) - b),
            meta_spans=int(bool(matching)),
            meta_exact=int(any(v.begin == l and v.end == b for v in matching)),
            DCTAE=aa.find("DCTAE") + 1,
        )
        for name, hits in zip(
            ["SE", "OSC"],
            hm.hmmsearch(
                hmms, [digitize("test", aa)], cpus=1, Z=int(r["n_proteins"]), E=1e-5
            ),
        ):
            if not hits:
                continue
            hit = hits[0]
            al = hit.best_domain.alignment
            d[name + "_score"] = round(hit.score, 1)
            d[name + "_from"] = al.target_from
            d[name + "_to"] = al.target_to
            d[name + "_pct"] = round(
                100 * (al.hmm_to - al.hmm_from + 1) / al.hmm_length, 1
            )
        rows.append(d)
save("dual.tsv", rows)
