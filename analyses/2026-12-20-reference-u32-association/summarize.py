"""Summarize derived calls from a fixed panel. Raw genomic files are not needed here."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
SEED = "GCA_963677705.1"
CUTOFF = 450


def read(path: Path) -> list[dict[str, str]]:
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path: Path, rows: list[dict]) -> None:
    with path.open("w") as f:
        w = csv.DictWriter(
            f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


def join(panel: Path, calls: Path) -> list[dict]:
    metadata = read(panel)
    values = read(calls)
    if len({r["acc"] for r in values}) != len(values):
        raise ValueError("Duplicate call")
    index = {r["acc"]: r for r in values}
    if len({r["acc"] for r in metadata}) != len(metadata) or {
        r["acc"] for r in metadata
    } != set(index):
        raise ValueError("Not a one-to-one match")
    return [dict(r, **index[r["acc"]]) for r in metadata]


def summarize(panel: Path, calls: Path, output: Path) -> None:
    rows = join(panel, calls)
    if len({r["species"] for r in rows}) != len(rows):
        raise ValueError("Repeated species")
    if any(r["osc"] != "1" for r in rows):
        raise ValueError("Check the input panel")
    seedgenus = next(r["genus"] for r in rows if r["acc"] == SEED)
    shared = set.intersection(
        *({r["genus"] for r in rows if r["se"] == k} for k in "01")
    )
    subsets = {
        "all": rows,
        "minus_seed_genus": [r for r in rows if r["genus"] != seedgenus],
        "Myxococcota": [r for r in rows if r["screen_phylum"] == "Myxococcota"],
        "Spirochaetota": [r for r in rows if r["screen_phylum"] == "Spirochaetota"],
        "length550": [r for r in rows if int(r["cyclase_len"]) >= 550],
        "contamination5": [r for r in rows if float(r["contamination"]) <= 5],
        "metagenomes": [r for r in rows if r["category"] == "derived from metagenome"],
        "overlapping_genera": [r for r in rows if r["genus"] in shared],
        "restrict": [
            r
            for r in rows
            if r["genus"] != seedgenus
            and float(r["contamination"]) <= 5
            and int(r["cyclase_len"]) >= 550
        ],
    }
    results = []
    for name, subset in subsets.items():
        for cutoff in [CUTOFF, 350, 500, 600] if name == "all" else [CUTOFF]:
            for state in "01":
                group = [r for r in subset if r["se"] == state]
                pos = [r for r in group if float(r["u_bits"]) >= cutoff]
                row = {
                    "subset": name,
                    "bits": cutoff,
                    "se": state,
                    "total": len(group),
                    "u32": len(pos),
                    "genera": len({r["genus"] for r in group}),
                    "positive_genera": len({r["genus"] for r in pos}),
                    "pf04116": sum(int(r["fa"]) for r in group),
                    "alt_pass": sum(int(r["alt_pass"]) > 0 for r in group),
                }
                for key, fn in [
                    ("linked", lambda r: r["linked"] == "1"),
                    ("unresolved", lambda r: r["u_cyclase_gap"] == ""),
                    ("same_contig_distant", lambda r: int(r["u_cyclase_gap"] or 0) > 6),
                    ("dual_domain_neighbor", lambda r: r["u_both_domains_gap"] == "1"),
                ]:
                    row[key] = sum(fn(r) for r in pos) if cutoff == CUTOFF else "NA"
                results.append(row)
    write(output / "summary.tsv", results)
    positives = [r for r in rows if r["se"] == "0" and float(r["u_bits"]) >= CUTOFF]
    write(
        output / "carriers.tsv",
        [
            {
                k: r[k]
                for k in [
                    "acc",
                    "species",
                    "sample",
                    "project",
                    "category",
                    "u_bits",
                    "u_cyclase_gap",
                ]
            }
            for r in positives
        ],
    )
    print("Two-state genera:", sorted(shared))
    print("Candidate projects:", len({r["project"] for r in positives}))
    print(
        "All matched proteins per representative:",
        sorted({int(r["u_hits"]) for r in rows if r["u_gene"]}),
    )
    print(
        "Minimum matched query span:",
        min(float(r["u_span"]) for r in rows if r["u_gene"]),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--calls", type=Path, default=HERE / "calls.tsv")
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    summarize(HERE / "panel.tsv", args.calls, args.out)
