"""Measure gene order and resolve the two profile matches in possible epoxidase-cyclase fusions."""

from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pyhmmer as hm
from screen import digitize, label, proteins, verify
from summarize import HERE, join, read, write


def inspect(job: tuple[dict, Path]) -> dict:
    r, work = job
    path = work / "genomes" / (r["acc"] + ".fna.gz")
    verify(path, r["genome_sha256"])
    seqs, coords = proteins(path)
    counts = Counter(g.split("_")[0] for g in seqs)
    u, c, e = r["u_gene"], r["cyclase_gene"], r["se_gene"]
    result = {"acc": r["acc"], "se": r["se"]}
    flanks = []
    for prefix, key in (("u", u), ("osc", c), ("se", e)):
        if key:
            ctg, start, end, strand, _ = coords[key]
            part, ordinal = key.split("_")
            left = int(ordinal) - 1
            right = counts[part] - int(ordinal)
            if prefix != "se":
                flanks.append(min(left, right))
        else:
            ctg = start = end = strand = left = right = ""
        for k, val in zip(
            ("contig", "start", "end", "strand", "left", "right"),
            (ctg, start, end, strand, left, right),
            strict=True,
        ):
            result[prefix + "_" + k] = val
    if result["u_contig"] == result["osc_contig"]:
        gap = int(r["u_cyclase_gap"])
        result["order"] = "observed within six" if gap <= 6 else "observed farther"
        result["bp_gap"] = (
            max(coords[u][1], coords[c][1]) - min(coords[u][2], coords[c][2]) - 1
        )
        result["same_strand"] = int(coords[u][3] == coords[c][3])
    else:
        gap = 1 + sum(flanks)
        result["order"] = (
            "could join within six" if gap <= 6 else "flanks exclude simple join"
        )
        result["bp_gap"] = result["same_strand"] = ""
    result["min_gene_steps"] = gap
    result["same_orf"] = int(c == e)
    for prefix, pid in [("epoxidase", "PF08491"), ("cyclase_C", "PF13243")]:
        start = end = ""
        if c == e:
            profile = work / "references" / (pid + ".hmm")
            verify(
                profile,
                next(
                    line.split()[0]
                    for line in (HERE / "references.sha256").read_text().splitlines()
                    if line.endswith(profile.name)
                ),
            )
            with hm.plan7.HMMFile(profile) as f:
                query = f.read()
            (hits,) = hm.hmmsearch(
                [query], [digitize(c, seqs[c])], Z=len(seqs), cpus=1, E=1e-5
            )
            if len(hits) == 0 or label(hits[0].name) != c:
                raise ValueError("Expected both profiles in " + r["acc"])
            a = hits[0].best_domain.alignment
            start, end = a.target_from, a.target_to
        result[prefix + "_from"] = start
        result[prefix + "_to"] = end
    return result


def counts(rows: list[dict]) -> None:
    for g in ("0", "1"):
        group = [r for r in rows if r["se"] == g]
        print("se", g, len(group), Counter(r["order"] for r in group))
        near = [r for r in group if r["order"] == "observed within six"]
        print(
            "adjacent",
            sum(int(r["min_gene_steps"]) == 1 for r in near),
            "same strand",
            sum(int(r["same_strand"]) for r in near),
        )
        fusions = [r for r in group if int(r["same_orf"])]
        print(
            "same ORF",
            len(fusions),
            "nonoverlap",
            sum(
                int(r["epoxidase_to"]) < int(r["cyclase_C_from"])
                or int(r["cyclase_C_to"]) < int(r["epoxidase_from"])
                for r in fusions
            ),
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path)
    p.add_argument("--out", type=Path, default=Path("derived"))
    p.add_argument("--workers", type=int, default=4)
    args = p.parse_args()
    if args.work:
        args.out.mkdir(exist_ok=True, parents=True)
        candidates = [
            r for r in join(HERE / "panel.tsv", HERE / "calls.tsv") if r["u_gene"]
        ]
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            data = list(pool.map(inspect, [(r, args.work) for r in candidates]))
        write(args.out / "context.tsv", data)
        counts(data)
    else:
        counts(read(HERE / "context.tsv"))
