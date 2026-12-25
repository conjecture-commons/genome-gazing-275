"""Infer the same taxon panel under the same model after species dereplication."""

import re
import subprocess
from concurrent.futures import ThreadPoolExecutor

from fen_trees import SeqIO, exe, root

seq = {
    k: {r.id: str(r.seq) for r in SeqIO.parse(root / (k + ".faa"), "fasta")}
    for k in ["core", "OSC", "U"]
}
common = set.intersection(*(set(d) for d in seq.values())) - {
    "GCA_003155595.1",
    "GCA_050014215.1",
}
failed = set()
for k in seq:
    failed.update(
        re.findall(
            r"(GC[AF]_\d+\.\d+)\s+\S+%\s+failed",
            (root / "cache" / (k + ".log")).read_text(),
        )
    )


def fit(job):
    k, subset, tag = job
    p = root / (k + tag + ".faa")
    with p.open("w") as f:
        for a in sorted(subset):
            print(">" + a, seq[k][a], sep="\n", file=f)
    print(p, len(subset), flush=True)
    with (root / "cache" / (k + tag + ".log")).open("w") as out:
        subprocess.run(
            [
                str(exe),
                "-s",
                str(p),
                "-m",
                "LG+G4",
                "-B",
                "1000",
                "-seed",
                "275",
                "-T",
                "4" if k == "core" else "1",
                "-redo",
            ],
            stdout=out,
            stderr=subprocess.STDOUT,
            check=True,
        )


if __name__ == "__main__":
    with ThreadPoolExecutor(6) as pool:
        list(
            pool.map(
                fit,
                [
                    (k, s, tag)
                    for tag, s in [("matched", common), ("clean", common - failed)]
                    for k in seq
                ],
            )
        )
