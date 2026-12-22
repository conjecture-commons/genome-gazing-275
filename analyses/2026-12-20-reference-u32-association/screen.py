"""Recalculate all calls in the fixed panel from genomic FASTA and versioned profiles."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pyhmmer as hm
import pyrodigal
from Bio import SeqIO
from references import PROFILES

HERE = Path(__file__).resolve().parent
ALPHA = hm.easel.Alphabet.amino()
SEED_ACCESSION = "GCA_963677705.1"
SEED_GENE = "c0_3633"
U_CUTOFF = 450
MAX_DISTANCE = 6
PROFILE_E = 1e-5
PHMMER_Z = 1_000_000
MIN_SE = 30
MIN_CYCLASE = 100


def proteins(path: Path) -> tuple[dict, dict]:
    """Index sequences as in the source screen, retaining original coordinates."""
    with gzip.open(path, "rt") as handle:
        records = [r for r in SeqIO.parse(handle, "fasta") if len(r.seq) > 500]
    sequences = [bytes(r.seq) for r in records]
    finder = pyrodigal.GeneFinder(meta=False)
    finder.train(*sequences)
    raw = {}
    coords = {}
    for i, seq in enumerate(sequences):
        for j, gene in enumerate(finder.find_genes(seq), 1):
            key = f"c{i}_{j}"
            raw[key] = gene.translate().rstrip("*")
            coords[key] = (records[i].id, gene.begin, gene.end, gene.strand, len(seq))
    return raw, coords


def digitize(name: str, seq: str) -> hm.easel.DigitalSequence:
    return hm.easel.TextSequence(name=name.encode(), sequence=seq).digitize(ALPHA)


def label(value: bytes | str) -> str:
    return value.decode() if isinstance(value, bytes) else value


def gap(x: str, y: str) -> int | None:
    """A missing value is unobservable; genes on different fragments are never scored far."""
    if not x or not y:
        return None
    c, i = x.split("_")
    d, j = y.split("_")
    return abs(int(i) - int(j)) if c == d else None


def nearest(keys: list, anchor: str) -> int | None:
    return min((d for x in keys if (d := gap(x, anchor)) is not None), default=None)


def span(hit, query) -> float:
    aln = hit.best_domain.alignment
    return (aln.hmm_to - aln.hmm_from + 1) / len(query)


def scan(job: tuple) -> dict:
    acc, cache, refs, query, out = job
    raw, coords = proteins(cache / (acc + ".fna.gz"))
    targets = [digitize(k, s) for k, s in raw.items()]
    profiles = []
    for pid in PROFILES:
        with hm.plan7.HMMFile(refs / (pid + ".hmm")) as f:
            profiles.append(f.read())
    pf = {}
    for result in hm.hmmsearch(profiles, targets, cpus=1, E=PROFILE_E):
        pf[label(result.query.name)] = [
            (label(h.name), round(h.score, 1)) for h in result if h.reported
        ]

    def best(name: str) -> tuple:
        return max(pf[name], key=lambda v: v[1], default=("", 0))

    def keys(name: str, cutoff: float) -> set:
        return {k for k, s in pf[name] if s >= cutoff}

    c, cs = best("SQHop_cyclase_C")
    osc = int(cs >= MIN_CYCLASE and "DCTAE" in raw.get(c, ""))
    se_gene, se_score = best("SE")
    _, fa_score = best("FA_hydroxylase")
    q = [digitize(k, s) for k, s in query.items()]
    u, alt = hm.phmmer(q, targets, cpus=1, Z=PHMMER_Z, E=100)
    hits = [h for h in u if h.reported]
    alt_hits = [h for h in alt if h.reported]
    score = hits[0].score if hits else 0
    uid = label(hits[0].name) if score >= U_CUTOFF else ""
    qualifying = [label(h.name) for h in hits if h.score >= U_CUTOFF]
    near = nearest(qualifying, c) if osc else None
    cm = keys("CM_2", 30)
    dahp = keys("DAHP_synth_1", 30)
    fusion = cm & dahp
    row = {
        "acc": acc,
        "n_proteins": len(raw),
        "cyclase_gene": c,
        "cyclase_bits": cs,
        "cyclase_len": len(raw.get(c, "")),
        "osc": osc,
        "se_bits": se_score,
        "se": int(se_score >= MIN_SE),
        "se_gene": se_gene if se_score >= MIN_SE else "",
        "se_cyclase_gap": gap(se_gene, c) if se_score >= MIN_SE and osc else None,
        "fa": int(fa_score >= 30),
        "u_bits": round(score, 2),
        "u_gene": uid,
        "u_length": len(raw.get(uid, "")),
        "u_hits": len(qualifying),
        "u_span": round(span(hits[0], q[0]), 4) if uid else "",
        "u_pfam": dict(pf["Peptidase_U32"]).get(uid, ""),
        "u_cyclase_gap": near,
        "linked": int(near is not None and near <= MAX_DISTANCE),
        "u_cm_gap": nearest(cm, uid),
        "u_dahp_gap": nearest(dahp, uid),
        "u_both_domains_gap": nearest(fusion, uid),
        "alt_bits": round(alt_hits[0].score, 2) if alt_hits else 0,
        "alt_pass": sum(h.evalue <= 1e-5 and span(h, q[1]) >= 0.7 for h in alt_hits),
    }
    with (out / (acc + ".faa")).open("w") as f:
        for k in qualifying:
            print(">" + acc + "|" + k, raw[k], sep="\n", file=f)
    with (out / (acc + ".tsv")).open("w") as f:
        print(
            "gene",
            "contig",
            "start",
            "end",
            "strand",
            "contig_bp",
            "domains",
            sep="\t",
            file=f,
        )
        for gene in raw:
            if (
                gene in qualifying
                or (gene == se_gene and se_score >= MIN_SE)
                or gene == c
                or any(
                    (gap(gene, k) or 0) <= MAX_DISTANCE and gap(gene, k) is not None
                    for k in qualifying
                )
            ):
                profiles_hit = [n for n in pf if gene in keys(n, 30)]
                print(gene, *coords[gene], ",".join(profiles_hit), sep="\t", file=f)
    return row


def verify(path: Path, expected: str) -> None:
    with gzip.open(path, "rb") if path.suffix == ".gz" else path.open("rb") as f:
        if hashlib.sha256(f.read()).hexdigest() != expected:
            raise ValueError(f"Digest changed for {path.name}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path, help="contains genomes/ and references/")
    parser.add_argument("--panel", type=Path, default=HERE / "panel.tsv")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    refs = args.work / "references"
    cache = args.work / "genomes"
    out = args.work / "predicted"
    out.mkdir(exist_ok=True, parents=True)
    with args.panel.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if len(rows) != len({r["acc"] for r in rows}):
        raise ValueError("Repeated genome")
    for row in rows:
        verify(cache / (row["acc"] + ".fna.gz"), row["genome_sha256"])
    for line in (HERE / "references.sha256").read_text().splitlines():
        digest, file = line.split()
        verify(refs / file, digest)
    seed, coords = proteins(cache / (SEED_ACCESSION + ".fna.gz"))
    if coords[SEED_GENE][0] != "OY782497.1" or len(seed[SEED_GENE]) != 425:
        raise ValueError("Reference mismatch")
    query = {
        "u32": seed[SEED_GENE],
        "alt": str(SeqIO.read(refs / "B7FXW1.faa", "fasta").seq),
    }
    jobs = [(row["acc"], cache, refs, query, out) for row in rows]
    with (
        ProcessPoolExecutor(max_workers=args.workers) as pool,
        (args.output or args.work / "calls.tsv").open("w") as f,
    ):
        for i, row in enumerate(pool.map(scan, jobs)):
            if not i:
                writer = csv.DictWriter(
                    f, fieldnames=list(row), delimiter="\t", lineterminator="\n"
                )
                writer.writeheader()
            writer.writerow(row)
            if i % 10 == 0:
                print(i + 1, row["acc"], flush=True)
                f.flush()


if __name__ == "__main__":
    main()
