"""Run from 275-u32-sterol with Biopython 1.89 and PyHMMER 0.12.3."""

import csv
from hashlib import sha256
from pathlib import Path

import pyhmmer as hm
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices

panel = Path("contrib/analyses/2026-12-20-reference-u32-association")
cache = Path("results/u32-next/cache/proteomes")
out = Path("results/product-audit")
out.mkdir(exist_ok=True)


def rows(path, key="acc"):
    with path.open() as stream:
        return {r[key]: r for r in csv.DictReader(stream, delimiter="\t")}


def save(name, records):
    with (out / name).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, records[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


calls = rows(panel / "calls.tsv")
meta = rows(panel / "panel.tsv")
windows = rows(Path("results/u32-next/window.tsv"))
dual = [a for a, r in calls.items() if r["se"] == "1" and float(r["u_bits"]) >= 450]
assert len(dual) == 12
controls = ["GCF_000335475.2", "GCF_000170895.1", "GCF_000737325.1"]
queries = dual + ["GCA_963677705.1"]
seq = {}
hits, summary = [], []
alphabet = hm.easel.Alphabet.amino()
profiles = []
for pf in ("PF08491", "PF13243"):
    with hm.plan7.HMMFile(f"results/u32-audit/references/{pf}.hmm") as f:
        profiles.append(f.read())
for acc in queries + controls:
    call = calls[acc]
    proteins = {
        r.id.split("|")[1]: str(r.seq)
        for r in SeqIO.parse(cache / f"{acc}.faa", "fasta")
    }
    seq[acc] = proteins[call["cyclase_gene"]]
    assert (
        sha256((cache / f"{acc}.faa").read_bytes()).hexdigest()
        == windows[acc]["protein_sha256"]
    ), acc
    if acc not in dual:
        continue
    assert call["u_hits"] == "1"
    coords = rows(cache / f"{acc}.tsv", "gene")
    u = coords[call["u_gene"]]["contig"]
    targets = [
        hm.easel.TextSequence(name=k.encode(), sequence=v).digitize(alphabet)
        for k, v in proteins.items()
    ]
    contigs = [set(), set()]
    for i, result in enumerate(hm.hmmsearch(profiles, targets, E=1e-5, cpus=1)):
        for h in result:
            if not h.reported:
                continue
            gene = h.name if isinstance(h.name, str) else h.name.decode()
            bits = round(h.score, 1)
            if bits < (30, 100)[i] or (i and "DCTAE" not in proteins[gene]):
                continue
            contig = coords[gene]["contig"]
            contigs[i].add(contig)
            hits.append(
                {
                    "acc": acc,
                    "profile": ("PF08491", "PF13243")[i],
                    "gene": gene,
                    "contig": contig,
                    "bits": bits,
                    "evalue": h.evalue,
                }
            )
    se, osc = contigs
    assert coords[call["se_gene"]]["contig"] in se
    assert coords[call["cyclase_gene"]]["contig"] in osc
    summary.append(
        {
            "acc": acc,
            "project": meta[acc]["project"],
            "sample": meta[acc]["sample"],
            "source": meta[acc]["category"],
            "phylum": meta[acc]["screen_phylum"],
            "u_contig": u,
            "se_on_u": int(u in se),
            "osc_on_u": int(u in osc),
            "se_with_osc": int(bool(se & osc)),
            "triple": int(u in se & osc),
        }
    )
save("hits.tsv", hits)
save("linkage.tsv", summary)
wet = "GCA_988139075.1"
key = wet + "_c0_1459"
seq[wet] = next(
    str(r.seq)
    for r in SeqIO.parse("results/u32-next/cache/wide/cycl.faa", "fasta")
    if r.id == key
)
assert (
    sha256(seq[wet].encode()).hexdigest()
    == rows(Path("results/dttae/unique.tsv"), "id")[key]["sha256"]
)
queries.append(wet)
assert len(queries) == 14
aligner = Align.PairwiseAligner(
    mode="local",
    substitution_matrix=substitution_matrices.load("BLOSUM62"),
    open_gap_score=-11,
    extend_gap_score=-1,
)
halves = rows(Path("results/fusions/halves.tsv"))


def region(acc):
    if acc in halves:
        h = halves[acc]
        assert h["gene"] == calls[acc]["cyclase_gene"]
        return seq[acc][int(h["osc_from"]) - 1 : int(h["osc_to"])]
    return seq[acc]


pairs = []
for a in queries:
    for b in controls:
        x, y = region(a), region(b)
        aln = aligner.align(x, y)[0]
        c = aln.counts()
        n = c.identities + c.mismatches
        pairs.append(
            {
                "query": a,
                "reference": b,
                "score": aln.score,
                "paired": n,
                "identical": c.identities,
                "identity_pct": round(100 * c.identities / n, 1),
                "query_aa": len(x),
                "ref_aa": len(y),
                "query_start": int(aln.aligned[0][0][0]) + 1,
                "query_end": int(aln.aligned[0][-1][1]),
                "ref_start": int(aln.aligned[1][0][0]) + 1,
                "ref_end": int(aln.aligned[1][-1][1]),
            }
        )
save("comparisons.tsv", pairs)
