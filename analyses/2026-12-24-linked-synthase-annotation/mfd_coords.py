import csv
import gzip
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from fen_panel import SeqIO, cache, proteins

out = Path("results/fen-gap")


def coords(n):
    a = "GCA_" + n + ".1"
    path = cache / (a + ".fna.gz")
    raw, pos = proteins(path)
    with gzip.open(path, "rt") as f:
        dna = {r.id: str(r.seq) for r in SeqIO.parse(f, "fasta")}
    assert raw == {
        r.id.split("|")[1]: str(r.seq)
        for r in SeqIO.parse(cache / (a + ".faa"), "fasta")
    }
    return [
        [a + "|" + k, *v, len(raw[k]), dna[v[0]].count("N")] for k, v in pos.items()
    ]


if __name__ == "__main__":
    with ProcessPoolExecutor(4) as pool, (out / "coords.tsv").open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["id", "contig", "start", "end", "strand", "bp", "aa", "Ns"])
        for rows in pool.map(
            coords, ["963723955", "963782545", "963796685", "963824555"]
        ):
            w.writerows(rows)
