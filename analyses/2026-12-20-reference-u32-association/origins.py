"""Follow public BioSample attributes to ENA read records. No sequence downloads."""

from __future__ import annotations

import argparse
import csv
import io
import json
import re
import time
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

from summarize import HERE, join, read, write


def cache_get(url: str, path: Path) -> bytes:
    if path.is_file():
        return path.read_bytes()
    for attempt in range(4):
        try:
            time.sleep(0.5)
            with urlopen(url, timeout=90) as f:
                data = f.read()
            path.write_bytes(data)
            return data
        except OSError:
            if attempt == 3:
                raise
            time.sleep(2**attempt)
    raise RuntimeError("Request failed")


def ena(parent: str, cache: Path) -> list[dict]:
    query = {
        "accession": parent,
        "result": "read_run",
        "format": "tsv",
        "fields": "study_accession,run_accession,sample_accession,study_title,sample_title",
    }
    table = cache_get(
        "https://www.ebi.ac.uk/ena/portal/api/filereport?" + urlencode(query),
        cache / (parent + ".tsv"),
    )
    if (
        not table.startswith(b"run_accession\t")
        and b"run_accession" not in table.split(b"\n")[0]
    ):
        raise ValueError("Unexpected response for " + parent)
    return list(csv.DictReader(io.StringIO(table.decode()), delimiter="\t"))


def load_reports(rows: list[dict], cache: Path) -> dict:
    ids = [r["acc"] for r in rows]
    out = {}
    for i in range(0, len(ids), 15):
        batch = ids[i : i + 15]
        if not all(re.fullmatch(r"GC[AF]_\d+[.]\d+", x) for x in batch):
            raise ValueError("Nonstandard accession")
        url = (
            "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/"
            + ",".join(batch)
            + "/dataset_report?page_size=100"
        )
        payload = json.loads(cache_get(url, cache / ("batch_" + str(i) + ".json")))
        out.update(
            {
                report["accession"]: report["assembly_info"]
                for report in payload["reports"]
            }
        )
    if set(ids) != set(out):
        raise ValueError("Unexpected NCBI assembly set")
    return out


def trace(rows: list[dict], cache: Path) -> list[dict]:
    meta = load_reports(rows, cache)
    out = []
    for row in rows:
        x = row["acc"]
        report = meta[x]
        biosample = report["biosample"]
        if biosample["accession"] != row["sample"]:
            raise ValueError("BioSample changed for " + x)
        attributes = {
            item["name"]: item.get("value", "") for item in biosample["attributes"]
        }
        parents = set()
        for key in (
            "derived_from",
            "sample derived from",
            "value",
            "note",
            "sample_name",
            "isolate",
        ):
            parents.update(
                re.findall(r"(?:SAM[NED][A-Z]?|[EDS]R[RS])\d+", attributes.get(key, ""))
            )
        parents.discard(row["sample"])
        studies = set()
        runs = set()
        for parent in sorted(parents):
            if re.fullmatch(r"[SED]RR\d+", parent):
                runs.add(parent)
            for library in ena(parent, cache):
                runs.add(library["run_accession"])
                studies.add(library["study_accession"])
        parent_projects = {
            p
            for line in report.get("bioproject_lineage", [])
            for project in line.get("bioprojects", [])
            for p in project.get("parent_accessions", [])
        }
        out.append(
            {
                "acc": x,
                "scope": row["scope"],
                "sample": row["sample"],
                "project": report["bioproject_accession"],
                "project_parents": ",".join(sorted(parent_projects)),
                "source_ids": ",".join(sorted(parents)),
                "read_studies": ",".join(sorted(studies)),
                "read_runs": ",".join(sorted(runs)),
            }
        )
    return out


def summarize(rows: list[dict]) -> None:
    records = {r["acc"]: r for r in rows}
    if len(records) != len(rows):
        raise ValueError("Duplicate records")

    def ids(x: str, field: str) -> set:
        return set(records[x][field].split(",")) - {""}

    by_kind = {
        "shared": set(),
        "distinct_run_lists": set(),
        "distinct_parent_ids_only": set(),
        "unresolved": set(),
    }
    for r in read(HERE / "same_species.tsv"):
        x = r["acc"]
        for y in filter(None, r["linked_matches"].split(",")):
            if any(ids(x, k) & ids(y, k) for k in ["source_ids", "read_runs"]):
                kind = "shared"
            elif ids(x, "read_runs") and ids(y, "read_runs"):
                kind = "distinct_run_lists"
            elif ids(x, "source_ids") and ids(y, "source_ids"):
                kind = "distinct_parent_ids_only"
            else:
                kind = "unresolved"
            by_kind[kind].add(x)
    print(
        "Number of species per match type (nonexclusive)",
        {k: len(v) for k, v in by_kind.items()},
    )
    for key in ("source_ids", "read_runs"):
        has = [r["acc"] for r in rows if r["scope"] == "primary" and r[key]]
        print(key, len(has), "of", sum(r["scope"] == "primary" for r in rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--cache", type=Path, help="Fetch public records to an empty scratch directory"
    )
    parser.add_argument("--out", type=Path, default=Path("derived"))
    args = parser.parse_args()
    if args.cache:
        args.cache.mkdir(exist_ok=True, parents=True)
        args.out.mkdir(exist_ok=True, parents=True)
        relatives = join(HERE / "relatives.tsv", HERE / "relative_calls.tsv")
        data = trace(
            [r for r in relatives if r["scope"] != "other species"],
            args.cache,
        )
        write(args.out / "origins.tsv", data)
    else:
        data = read(HERE / "origins.tsv")
    summarize(data)
