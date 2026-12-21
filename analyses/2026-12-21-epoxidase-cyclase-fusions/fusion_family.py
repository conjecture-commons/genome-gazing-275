"""Recheck full proteomes of fusion candidates where original broad profile returned no hit."""

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pyhmmer as h

sys.path.insert(0, sys.argv[1])
from screen import digitize, proteins

D = Path(sys.argv[2])
F = Path(sys.argv[3])


def check(a):
    seq, _ = proteins(D / "genomes" / (a + ".fna.gz"))
    with h.plan7.HMMFile(D / "references/PF01136.hmm") as file:
        profile = file.read()
    (hits,) = h.hmmsearch(
        [profile], [digitize(k, s) for k, s in seq.items()], E=1e-5, cpus=1
    )
    return [a, len(seq), sum(x.reported for x in hits)]


if __name__ == "__main__":
    targets = [
        x["acc"]
        for x in csv.DictReader(
            (Path(__file__).parent / "panel.tsv").read_text().splitlines(),
            delimiter="\t",
        )
        if x["fusion"] == "1" and not x["family_bits"]
    ]
    with (
        ProcessPoolExecutor(max_workers=5) as pool,
        open(F / "family_check.tsv", "w") as f,
    ):
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["acc", "protein_count", "reported_PF01136"])
        w.writerows(pool.map(check, targets))
