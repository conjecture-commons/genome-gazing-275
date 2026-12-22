"""Write a directly labeled comparison of observed U32 hits and proximity."""

import argparse
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent


def chart(out: Path) -> None:
    with (HERE / "summary.tsv").open() as f:
        rows = [
            r
            for r in csv.DictReader(f, delimiter="\t")
            if r["subset"] == "all" and r["bits"] == "450"
        ]
    if [r["se"] for r in rows] != ["0", "1"]:
        raise ValueError("Unexpected summary")
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="900" height="410" viewBox="0 0 900 410" role="img" aria-labelledby="title desc">',
        '<title id="title">A reference-like U32 is more common when a conventional epoxidase is undetected</title>',
        '<desc id="desc">The upper comparison includes all species representatives. The lower comparison is limited to those with a U32 match. Linkage requires the two genes on the same assembled fragment.</desc>',
        '<rect width="900" height="410" fill="#fbfaf6"/>',
        '<g font-family="Arial, Helvetica, sans-serif" fill="#182e35">',
    ]
    for j, (num, den, label, sub) in enumerate(
        [
            (
                "u32",
                "total",
                "How often does the reference-like U32 occur?",
                "All species representatives with a candidate sterol cyclase",
            ),
            (
                "linked",
                "u32",
                "How often is U32 within six gene positions of the cyclase?",
                "Highest-scoring cyclase in each representative with a U32 match",
            ),
        ]
    ):
        y = 35 + j * 182
        svg.append(
            f'<text x="28" y="{y}" font-size="23" font-weight="bold">{label}</text>'
        )
        svg.append(
            f'<text x="28" y="{y + 25}" font-size="17" fill="#405c63">{sub}</text>'
        )
        for i, row in enumerate(rows):
            n = int(row[num])
            d = int(row[den])
            yy = y + 46 + i * 40
            color = ["#086e68", "#925226"][i]
            state = ["Epoxidase undetected", "Epoxidase detected"][i]
            svg += [
                f'<text x="28" y="{yy + 18}" font-size="18">{state}</text>',
                f'<rect x="240" y="{yy}" width="465" height="22" fill="#e4e8e6"/>',
                f'<rect x="240" y="{yy}" width="{465 * n / d:.3f}" height="22" fill="{color}"/>',
                f'<text x="726" y="{yy + 18}" font-size="18" font-weight="bold">{n}/{d}   ({100 * n / d:.1f}%)</text>',
            ]
    svg += [
        '<path d="M28 180H872" stroke="#bdccca"/>',
        '<text x="28" y="380" font-size="16" fill="#405c63">Other top hits lay on separate fragments. Counting any qualifying cyclase adds one linked pair.</text>',
        "</g></svg>",
    ]
    out.write_text("\n".join(svg) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    chart(p.parse_args().output)
