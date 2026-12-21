"""Draw competitive RNA coverage from the count replay. No raw reads required."""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from html import escape
from pathlib import Path

HERE = Path(__file__).resolve().parent
INK = "#152f38"
MUTED = "#465f68"
TEAL = "#067569"
OCHRE = "#935123"


def rows(p):
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def draw(source):
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 960 562" width="960" height="562" role="img" aria-labelledby="title desc">',
        '<title id="title">RNA matches cover short portions of the two candidate genes</title>',
        '<desc id="desc">Positions covered after mapping against each study’s deposited genomes. Numbers are counts of pairs and distinct spans. The summary table gives exact values.</desc>',
        '<rect width="960" height="562" fill="#fbfaf6"/>',
        '<g font-family="Arial, Helvetica, sans-serif">',
    ]

    def label(x, y, txt, size=15, color=INK, bold=False, align="start"):
        svg.append(
            f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{700 if bold else 400}" fill="{color}" text-anchor="{align}">{escape(str(txt))}</text>'
        )

    def rect(x, y, w, h, fill):
        svg.append(
            f'<rect x="{x:.2f}" y="{y}" width="{w:.2f}" height="{h}" fill="{fill}"/>'
        )

    registry = {(r["bin"], r["gene"]): r for r in rows(HERE / "targets.tsv")}
    loci = defaultdict(set)
    for a in rows(source / "alignments.tsv"):
        gene = a["gene"]
        b = a["bin"]
        is_z = registry[b, gene]["site"] == "Zodletone"
        if a["stage"] != ("checked" if is_z else "screen"):
            continue
        g = registry[b, gene]
        left = int(g["start"])
        right = int(g["end"])
        for pos in range(max(int(a["start"]), left), min(int(a["end"]), right) + 1):
            loci[a["run"], b, gene].add(
                pos - left if g["strand"] == "1" else right - pos
            )
    counts = {(r["run"], r["bin"], r["gene"]): r for r in rows(source / "summary.tsv")}
    label(24, 34, "Where the RNA reads match", 24, bold=True)
    label(
        24,
        60,
        "Each gray bar spans a full predicted gene. Color marks positions covered by at least one matching read.",
        16,
        MUTED,
    )
    label(24, 99, "Study and sample", 15, bold=True)
    label(192, 99, "RNA library", 15, bold=True)
    for gene, x, color, txt in (
        ("U32", 340, TEAL, "U32"),
        ("cyclase", 644, OCHRE, "Cyclase"),
    ):
        label(x, 99, txt, 17, color, True)
        label(x + 282, 99, "Pairs / spans", 14, MUTED, True, "end")
    rect(24, 110, 906, 1, "#B4C5C5")
    order = ["Morning", "Afternoon", "Evening", "RAcontrol1", "RAcontrol2"]
    runs = sorted(rows(HERE / "runs.tsv"), key=lambda r: order.index(r["alias"]))
    y = 138
    for b, txt in (
        ("Zod_Metabat.1029", "Zodletone"),
        ("RA.bin29", "Rantoul 29"),
        ("RA.bin95", "Rantoul 95"),
        ("RA.bin96", "Rantoul 96*"),
    ):
        for r in runs:
            if r["site"] != registry[b, "U32"]["site"]:
                continue
            run = r["run"]
            sample = r["alias"].replace("RAcontrol", "rep. ")
            label(24, y, txt + " · " + sample, 14, bold=True)
            label(192, y, run, 14)
            for gene, x, color in (("U32", 340, TEAL), ("cyclase", 644, OCHRE)):
                row = counts[run, b, gene]
                n = int(row["length"])
                subj = loci[run, b, gene]
                assert int(row["positions"]) == len(subj)
                w = 202
                rect(x, y - 12, w, 13, "#DCE4E2")
                lo = None
                for i in range(n + 1):
                    if i in subj and lo is None:
                        lo = i
                    if i not in subj and lo is not None:
                        rect(x + lo * w / n, y - 12, (i - lo) * w / n, 13, color)
                        lo = None
                label(
                    x + 282,
                    y,
                    f"{row['competitive_pairs']} / {row['distinct_spans']}",
                    15,
                    INK,
                    bool(subj),
                    "end",
                )
            y += 33
        rect(24, y - 17, 906, 1, "#CFDAD9")
        y += 13
    label(
        24,
        496,
        "A span counts one distinct set of outer coordinates for the qualifying reads in a pair.",
        15,
        MUTED,
    )
    label(
        24,
        520,
        "Equal spans can reflect duplicate reads. A zero means no match passed the filters in that library.",
        15,
        MUTED,
    )
    label(
        24,
        544,
        "* Rantoul 96 is an additional genome from the same study, outside the original group of 33.",
        14,
        MUTED,
    )
    svg.append("</g></svg>")
    return "\n".join(svg) + "\n"


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--tables", type=Path, default=HERE)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    args.output.write_text(draw(args.tables))
