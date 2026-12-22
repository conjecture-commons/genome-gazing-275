"""Download the versioned NCBI assemblies in the fixed panel. Keep raw files outside Git."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import re
import time
from pathlib import Path
from urllib.request import urlopen
from zipfile import BadZipFile, ZipFile

HERE = Path(__file__).resolve().parent
API = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/"
BATCH = 8


def fetch(batch: list[str], dest: Path) -> None:
    """Download a small NCBI Datasets archive and keep the original FASTA bytes."""
    url = API + ",".join(batch) + "/download?include_annotation_type=GENOME_FASTA"
    for attempt in range(4):
        try:
            with urlopen(url, timeout=150) as req:
                archive = ZipFile(io.BytesIO(req.read()))
            with archive:
                for acc in batch:
                    names = [
                        n
                        for n in archive.namelist()
                        if f"/{acc}/" in n and n.endswith(".fna")
                    ]
                    if len(names) != 1:
                        raise ValueError(f"{acc}: {len(names)} genome files")
                    data = archive.read(names[0])
                    if not data.startswith(b">"):
                        raise ValueError(acc)
                    tmp = dest / (acc + ".part")
                    tmp.write_bytes(gzip.compress(data, compresslevel=1, mtime=0))
                    tmp.replace(dest / (acc + ".fna.gz"))
            return
        except (OSError, BadZipFile, ValueError, EOFError) as exc:
            print(f"Retry {attempt + 1}: {exc}", flush=True)
            time.sleep(2**attempt)
    if len(batch) > 1:
        for acc in batch:
            fetch([acc], dest)
    else:
        raise RuntimeError(batch[0])


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--panel", type=Path, default=HERE / "panel.tsv")
    args = parser.parse_args()
    args.cache.mkdir(exist_ok=True, parents=True)
    with args.panel.open() as fh:
        ids = [r["acc"] for r in csv.DictReader(fh, delimiter="\t")]
    if len(set(ids)) != len(ids) or not all(
        re.fullmatch(r"GC[AF]_\d+[.]\d+", a) for a in ids
    ):
        raise ValueError("Invalid accession panel")
    todo = [x for x in ids if not (args.cache / (x + ".fna.gz")).exists()]
    for i in range(0, len(todo), BATCH):
        fetch(todo[i : i + BATCH], args.cache)
        print(f"{min(i + BATCH, len(todo))} of {len(todo)} fetched", flush=True)
        time.sleep(0.5)
    # The digest covers the original uncompressed FASTA, including sequence headers.
    with (args.cache / "genomes.sha256").open("w") as out:
        for x in ids:
            with gzip.open(args.cache / (x + ".fna.gz"), "rb") as f:
                print(hashlib.sha256(f.read()).hexdigest(), x + ".fna", file=out)


if __name__ == "__main__":
    main()
