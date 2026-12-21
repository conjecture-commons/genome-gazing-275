"""Compare the two predicted U32 ligand sets across reference-like proteins and four controls."""

from __future__ import annotations

import argparse
import csv
import re
from collections import Counter
from pathlib import Path

from Bio import SeqIO
from pyfamsa import Aligner, Sequence

HERE = Path(__file__).resolve().parent
ASSOC = HERE.parent / "2026-12-20-reference-u32-association"
REF = "GCA_963677705.1"
CONTROL = {"P45527": "UbiU", "P45475": "UbiV", "P76403": "TrhP", "P76104": "RlhA"}
FIRST = (181, 185, 191, 215)
SECOND = (359, 364, 367, 370)
SECOND_PATTERN = r"C....C..C..C"


def read(path: Path) -> list[dict]:
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path: Path, rows: list[dict]) -> None:
    with path.open("w") as f:
        w = csv.DictWriter(
            f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


def align(seqs: dict[str, str], method: str) -> dict[str, str]:
    aln = Aligner(guide_tree=method, threads=1).align(
        [Sequence(k.encode(), s.encode()) for k, s in seqs.items()]
    )
    return {r.id.decode(): r.sequence.decode() for r in aln}


def mapped(aln: dict[str, str]) -> dict[str, str]:
    cols = [i for i, a in enumerate(aln[REF]) if a != "-"]
    return {k: "".join(row[i] for i in cols) for k, row in aln.items()}


def compare(work: Path, out: Path) -> None:
    calls = read(ASSOC / "calls.tsv")
    ids = {r["acc"]: r for r in calls if float(r["u_bits"]) >= 450}
    if any(int(r["u_hits"]) != 1 for r in ids.values()):
        raise ValueError("Expected one reference-like match")
    seqs = {
        x: str(SeqIO.read(work / "predicted" / (x + ".faa"), "fasta").seq) for x in ids
    }
    ctrls = {
        x: str(SeqIO.read(work / "references" / (x + ".faa"), "fasta").seq)
        for x in CONTROL
    }
    if len(seqs[REF]) != 425:
        raise ValueError("Unexpected reference")
    maps = mapped(align(seqs, "upgma"))
    check = mapped(align(seqs, "sl"))
    groups = {x: "SE" + r["se"] for x, r in ids.items()}
    groups.update(CONTROL)
    rows = []
    for x, s in {**seqs, **ctrls}.items():
        hit = re.search(SECOND_PATTERN, s)

        def residues(pos: tuple, x: str = x) -> str:
            if x not in maps:
                return "NA"
            return "".join(maps[x][j - 1] for j in pos)

        rows.append(
            {
                "accession": x,
                "group": groups[x],
                "length": len(s),
                "cysteines": s.count("C"),
                "first": residues(FIRST),
                "second": residues(SECOND),
                "W180": residues((180,)),
                "C211": residues((211,)),
                "first_alignment_agrees": (
                    all(maps[x][j - 1] == check[x][j - 1] for j in FIRST)
                    if x in maps
                    else "NA"
                ),
                "second_alignment_agrees": (
                    all(maps[x][j - 1] == check[x][j - 1] for j in SECOND)
                    if x in maps
                    else "NA"
                ),
                "exact_spacing_start": hit.start() + 1 if hit else "",
                "adjacent_dual_domain": (
                    ids[x]["u_both_domains_gap"] == "1" if x in ids else "NA"
                ),
            }
        )
    write(out / "sites.tsv", rows)

    def state(group: str, i: int) -> str:
        return "".join(sorted({maps[x][i - 1] for x in maps if groups[x] == group}))

    write(
        out / "positions.tsv",
        [
            {
                "position": i,
                "reference": seqs[REF][i - 1],
                "group0": state("SE0", i),
                "group1": state("SE1", i),
                "ref0": sum(
                    groups[x] == "SE0" and maps[x][i - 1] == seqs[REF][i - 1]
                    for x in maps
                ),
                "ref1": sum(
                    groups[x] == "SE1" and maps[x][i - 1] == seqs[REF][i - 1]
                    for x in maps
                ),
            }
            for i in range(1, 426)
        ],
    )
    print("Distinct sequences", len(set(seqs.values())))
    summarize(rows, read(out / "positions.tsv"))


def summarize(rows: list[dict], positions: list[dict]) -> None:
    for g in ("SE0", "SE1", "controls"):
        data = [
            r
            for r in rows
            if (
                r["group"] == g if g != "controls" else r["group"] not in ("SE0", "SE1")
            )
        ]
        print(
            g,
            len(data),
            "first",
            Counter(r["first"] for r in data),
            "second",
            Counter(r["second"] for r in data),
            "spacing",
            sum(bool(r["exact_spacing_start"]) for r in data),
            "W180",
            Counter(r["W180"] for r in data),
            "C211",
            Counter(r["C211"] for r in data),
            "dual",
            Counter(str(r["adjacent_dual_domain"]) for r in data),
        )
    differing = [
        r["position"]
        for r in positions
        if set(r["group0"]).isdisjoint(r["group1"])
        and "-" not in r["group0"] + r["group1"]
    ]
    print("Ungapped sites with disjoint residue sets", differing)
    print(
        "Core positions with any alignment disagreement",
        sum(
            str(r[key]) == "False"
            for r in rows
            for key in ["first_alignment_agrees", "second_alignment_agrees"]
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--work",
        type=Path,
        help="Raw-data work directory from the association analysis",
    )
    p.add_argument("--out", type=Path, default=Path("derived"))
    args = p.parse_args()
    if args.work:
        args.out.mkdir(exist_ok=True, parents=True)
        compare(args.work, args.out)
    else:
        summarize(read(HERE / "sites.tsv"), read(HERE / "positions.tsv"))
