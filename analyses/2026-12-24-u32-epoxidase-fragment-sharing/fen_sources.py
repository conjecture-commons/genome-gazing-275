"""Write the sample relationships from cached NCBI records and check read totals."""

import csv
import json
import re
import zipfile
from pathlib import Path

root = Path("results/fen1118")
with zipfile.ZipFile(root / "relatives.zip") as z:
    keep = {
        json.loads(line)["accession"]
        for line in z.read("ncbi_dataset/data/assembly_data_report.jsonl").splitlines()
    }
keep.add("GCA_964491625.1")
records = {}
for p in Path("results/followup").glob("ncbi*.json"):
    for r in json.loads(p.read_text())["reports"]:
        if r["accession"] in keep:
            b = r["assembly_info"]["biosample"]
            parents = next(
                (
                    x["value"]
                    for x in b["attributes"]
                    if x["name"] == "sample derived from"
                ),
                "",
            )
            records[r["accession"]] = [
                r["accession"],
                r["assembly_info"]["assembly_name"],
                b["accession"],
                b.get("geo_loc_name"),
                b.get("collection_date"),
                b.get("isolation_source"),
                parents,
            ]
with zipfile.ZipFile(root / "relatives.zip") as z:
    for line in z.read("ncbi_dataset/data/assembly_data_report.jsonl").splitlines():
        r = json.loads(line)
        b = r["assemblyInfo"]["biosample"]
        records.setdefault(
            r["accession"],
            [
                r["accession"],
                r["assemblyInfo"]["assemblyName"],
                b["accession"],
                b.get("geoLocName"),
                b.get("collectionDate"),
                b.get("isolationSource"),
                "",
            ],
        )
assert set(records) == keep
with (root / "sources.tsv").open("w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(
        ["acc", "bin", "sample", "place", "date", "source", "parent_ids_if_reported"]
    )
    w.writerows(records[k] for k in sorted(records))
runs = list(csv.DictReader((root / "parents.tsv").open(), delimiter="\t"))
for a in ["GCA_964491625.1", "GCA_964616265.1"]:
    assert set(records[a][-1].split(",")) == {r["sample_accession"] for r in runs}
for r in runs:
    run = r["run_accession"]
    total = sum(
        int(n)
        for n in re.findall(
            r"mapped (\d+) sequences", (root / (run + ".map.log")).read_text()
        )
    )
    assert total == int(r["read_count"]) * 2 and total * 151 == int(r["base_count"])
    print(run, total)
