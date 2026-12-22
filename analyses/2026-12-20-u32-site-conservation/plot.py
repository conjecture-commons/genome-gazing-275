"""Show measured distances in a single predicted squalene pose."""

import argparse
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent


def chart(out: Path) -> None:
    with (HERE / "alkenes.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if len(rows) != 6:
        raise ValueError("Expected six double bonds")
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="900" height="420" viewBox="0 0 900 420" role="img" aria-labelledby="title desc">',
        '<title id="title">In one model an internal squalene double bond lies closest to iron</title>',
        '<desc id="desc">Double bonds in order along squalene. Sterol synthesis requires epoxidation at one of the two ends. The distance to iron cannot establish catalysis.</desc>',
        '<rect width="900" height="420" fill="#fbfaf6"/>',
        '<g font-family="Arial, Helvetica, sans-serif" fill="#182e35">',
        '<text x="28" y="36" font-size="23" font-weight="bold">Which squalene double bond lies closest to iron?</text>',
        '<text x="28" y="63" font-size="17" fill="#405c63">Nearest carbon to an iron in the first predicted cluster, in ångströms (Å)</text>',
    ]
    for tick in (0, 3, 6, 9, 12, 15):
        x = 225 + tick * 38
        svg.extend(
            [
                f'<path d="M{x} 101V348" stroke="#d6dddb"/>',
                f'<text x="{x}" y="94" text-anchor="middle" font-size="15" fill="#405c63">{tick}</text>',
            ]
        )
    for i, row in enumerate(rows):
        n = float(row["nearest_Fe_B_A"])
        x = 225 + 38 * n
        y = 123 + 40 * i
        end = row["position"] == "terminal"
        label = "End" if end else "Internal"
        color = "#086e68" if end else "#5c657c"
        svg.extend(
            [
                f'<text x="28" y="{y + 6}" font-size="18" fill="{color}">Bond {i + 1} · {label}</text>',
                f'<path d="M225 {y}H{x:.2f}" stroke="{color}" stroke-width="4"/>',
                f'<circle cx="{x:.2f}" cy="{y}" r="7" fill="{color}"/>',
                f'<text x="{x + 16:.2f}" y="{y + 6}" font-weight="bold" font-size="17">{n:.3f}</text>',
            ]
        )
    svg += [
        '<text x="28" y="376" font-size="17">Sterol ring formation requires the epoxide at an end of squalene.</text>',
        '<text x="28" y="400" font-size="16" fill="#405c63">One Boltz-2 pose. The position of iron alone cannot identify the reacting atoms.</text>',
        "</g></svg>",
    ]
    out.write_text("\n".join(svg) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    chart(p.parse_args().output)
