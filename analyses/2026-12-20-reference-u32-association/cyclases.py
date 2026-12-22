"""Check whether other cyclase-profile hits also sit near the selected U32 proteins."""

from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pyhmmer as hm
from screen import (
    MAX_DISTANCE,
    MIN_CYCLASE,
    PROFILE_E,
    digitize,
    gap,
    label,
    proteins,
    verify,
)
from summarize import HERE, join, read, write


def scan(job: tuple[dict, Path]) -> list[dict]:
    row, work = job
    path = work / "genomes" / (row["acc"] + ".fna.gz")
    verify(path, row["genome_sha256"])
    seqs, coords = proteins(path)
    profile = work / "references/PF13243.hmm"
    digest = next(
        s.split()[0]
        for s in (HERE / "references.sha256").read_text().splitlines()
        if s.endswith(profile.name)
    )
    verify(profile, digest)
    with hm.plan7.HMMFile(profile) as f:
        query = f.read()
    targets = [digitize(g, s) for g, s in seqs.items()]
    (hits,) = hm.hmmsearch([query], targets, E=PROFILE_E, cpus=1)
    data = []
    for h in hits:
        if not h.reported:
            continue
        key = label(h.name)
        score = round(h.score, 1)
        motif = seqs[key].find("DCTAE") + 1
        steps = gap(key, row["u_gene"])
        ctg, start, end, strand, n = coords[key]
        data.append(
            {
                "acc": row["acc"],
                "se": row["se"],
                "gene": key,
                "primary": int(key == row["cyclase_gene"]),
                "bits": score,
                "length": len(seqs[key]),
                "motif_start": motif or "",
                "passes": int(score >= MIN_CYCLASE and motif > 0),
                "u_steps": steps,
                "within_six": int(steps is not None and steps <= MAX_DISTANCE),
                "sequence": ctg,
                "start": start,
                "end": end,
                "strand": strand,
                "contig_length": n,
            }
        )
    if sum(r["primary"] and r["passes"] for r in data) != 1:
        raise ValueError("Primary hit discrepancy")
    return data


def compare(data: list[dict]) -> None:
    for state in ["0", "1"]:
        rows = [r for r in data if r["se"] == state]
        candidates = [r for r in rows if int(r["passes"])]
        primary = [r for r in candidates if int(r["primary"])]
        if len(primary) != len({r["acc"] for r in rows}):
            raise ValueError("Missing or duplicate primary")
        nearby = {r["acc"] for r in candidates if int(r["within_six"])}
        observed = {r["acc"] for r in primary if int(r["within_six"])}
        print(
            "SE",
            state,
            "primary carriers",
            len(primary),
            "qualifying cyclases per assembly",
            Counter(Counter(r["acc"] for r in candidates).values()),
        )
        print(
            "Observed with best",
            len(observed),
            "with any",
            len(nearby),
            "additional",
            sorted(nearby - observed),
        )
        print(
            "Subthreshold neighboring DCTAE hits",
            [
                (r["acc"], r["gene"], r["bits"])
                for r in rows
                if int(r["within_six"]) and r["motif_start"] and not int(r["passes"])
            ],
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path)
    parser.add_argument("--out", type=Path, default=Path("derived"))
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.work:
        args.out.mkdir(exist_ok=True, parents=True)
        inputs = [
            (r, args.work)
            for r in join(HERE / "panel.tsv", HERE / "calls.tsv")
            if r["u_gene"]
        ]
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            results = [row for group in pool.map(scan, inputs) for row in group]
        write(args.out / "cyclases.tsv", results)
    else:
        results = read(HERE / "cyclases.tsv")
    compare(results)
