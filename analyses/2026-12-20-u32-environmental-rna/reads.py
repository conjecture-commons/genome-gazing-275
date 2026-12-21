"""Stage the five published runs. The no-argument check does not need these downloads."""

from __future__ import annotations

import argparse
import csv
import hashlib
import re
import subprocess
import time
from http.client import IncompleteRead
from pathlib import Path
from urllib.request import Request, urlopen

HERE = Path(__file__).resolve().parent


def digest(path, algo):
    with path.open("rb") as f:
        return hashlib.file_digest(f, algo).hexdigest()


def get(url, path, algo, expected):
    if path.is_file():
        if digest(path, algo) != expected:
            raise ValueError(f"Different local file: {path}")
        return
    partial = path.with_suffix(path.suffix + ".part")
    for attempt in range(6):
        if partial.exists() and digest(partial, algo) == expected:
            partial.replace(path)
            return
        start = partial.stat().st_size if partial.exists() else 0
        req = Request(url, headers={"Range": f"bytes={start}-"} if start else {})
        try:
            with urlopen(req, timeout=120) as source:
                if start and not (
                    source.status == 206
                    and source.headers.get("Content-Range", "").startswith(
                        f"bytes {start}-"
                    )
                ):
                    raise ValueError("Resume request returned the wrong range")
                with partial.open("ab" if start else "wb") as out:
                    while buf := source.read(1024 * 1024):
                        out.write(buf)
                size = source.headers.get("Content-Length")
                if size and partial.stat().st_size != start + int(size):
                    raise OSError(f"Partial download of {path.name}")
            if digest(partial, algo) != expected:
                raise ValueError(
                    f"Checksum mismatch for {partial.name}. Preserve or move it before trying again."
                )
            partial.replace(path)
            return
        except (OSError, IncompleteRead):
            if attempt >= 5:
                raise
            time.sleep(2**attempt)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("--run")
    args = p.parse_args()
    base = args.root.resolve()
    with (HERE / "runs.tsv").open() as f:
        runs = list(csv.DictReader(f, delimiter="\t"))
    if args.run and not any(r["run"] == args.run for r in runs):
        raise ValueError("Unknown run")
    for r in runs:
        run = r["run"]
        if args.run and args.run != run:
            continue
        if not re.fullmatch(r"SRR[0-9]+", run) or r["site"] not in (
            "Rantoul",
            "Zodletone",
        ):
            raise ValueError(run)
        d = base / r["site"]
        d.mkdir(parents=True, exist_ok=True)
        print(run, flush=True)
        if r["site"] == "Zodletone":
            for n in ("1", "2"):
                name = run + "_" + n + ".fastq.gz"
                url = r["source_" + n]
                assert url.startswith(
                    "https://ftp.sra.ebi.ac.uk/vol1/fastq/"
                ) and url.endswith("/" + name)
                get(url, d / name, "md5", r["md5_" + n])
        else:
            d = d / run
            d.mkdir(exist_ok=True)
            p = d / (run + ".sra")
            url = f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}"
            assert url == r["source_1"]
            get(url, p, "sha256", r["sra_sha256"])
            subprocess.run(["vdb-validate", str(p)], check=True)
            if not all((d / (run + f"_{mate}.fastq")).is_file() for mate in (1, 2)):
                subprocess.run(
                    [
                        "fasterq-dump",
                        str(p),
                        "--split-files",
                        "--threads",
                        "6",
                        "--outdir",
                        str(d),
                        "--temp",
                        str(d),
                    ],
                    check=True,
                )


if __name__ == "__main__":
    main()
