"""Download Fen-1118, one per Fen-1137 species and FEN-1088 outgroups."""

import gzip
import hashlib
import subprocess
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

root = Path("results/fen-history")
ids = []
for line in (root / "family.tsv").read_text().splitlines():
    acc, tax = line.split("\t")
    genus, species = tax.split(";")[-2:]
    if genus in ("g__Fen-1118", "g__FEN-1088") or (
        genus == "g__Fen-1137" and species.endswith(acc[7:16])
    ):
        ids.append(acc[3:])


def fetch(i):
    group = sorted(ids)[i : i + 5]
    p = root / "cache" / f"group{i}.zip"
    if not p.exists():
        url = (
            "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/"
            + ",".join(group)
            + "/download?include_annotation_type=GENOME_FASTA"
        )
        subprocess.run(
            ["curl", "--retry", "3", "-fsSL", "--max-time", "120", url, "-o", str(p)],
            check=True,
        )
    with zipfile.ZipFile(p) as z:
        for l in z.read("md5sum.txt").decode().splitlines():
            md, path = l.split()
            if path.endswith(".fna"):
                data = z.read(path)
                assert hashlib.md5(data).hexdigest() == md
                acc = path.split("/")[2]
                group.remove(acc)
                (root / "cache" / (acc + ".fna.gz")).write_bytes(
                    gzip.compress(data, compresslevel=2, mtime=0)
                )
    assert not group, group


if __name__ == "__main__":
    print(len(ids), flush=True)
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(fetch, range(0, len(ids), 5)))
