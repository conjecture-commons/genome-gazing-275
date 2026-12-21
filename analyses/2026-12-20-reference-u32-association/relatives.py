"""Audit candidate species across GTDB r232, keeping reassemblies separate from species counts."""

from __future__ import annotations

import argparse
import csv
import gzip
from collections import Counter
from pathlib import Path

from summarize import HERE, join, read, write


def build(meta: Path, genomes: Path, out: Path) -> None:
    """Filter the GTDB metadata download, or its exact accession subset, to carrier genera."""
    carriers = read(HERE / "carriers.tsv")
    primary = {r["acc"] for r in carriers}
    names = {r["species"] for r in carriers}
    genera = {r["genus"] for r in read(HERE / "panel.tsv") if r["acc"] in primary}
    records = []
    opener = gzip.open if meta.suffix == ".gz" else open
    with opener(meta, "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            t = r["gtdb_taxonomy"].split(";")
            if t[-2][3:] not in genera:
                continue
            x = r["accession"][3:]
            records.append(
                {
                    "acc": x,
                    "species": t[-1][3:],
                    "genus": t[-2][3:],
                    "gtdb_phylum": t[1][3:],
                    "rep": r["gtdb_representative"],
                    "scope": "primary"
                    if x in primary
                    else "same species"
                    if t[-1][3:] in names
                    else "other species",
                    "project": r["ncbi_bioproject"],
                    "sample": r["ncbi_biosample"],
                    "completeness": r["checkm2_completeness"],
                    "contamination": r["checkm2_contamination"],
                    "category": r["ncbi_genome_category"],
                    "type_material": r["ncbi_type_material_designation"],
                }
            )
    ordered = sorted(records, key=lambda r: r["acc"])
    if not primary <= {r["acc"] for r in ordered}:
        raise ValueError("Incomplete input")
    if len(ordered) != len({r["acc"] for r in ordered}):
        raise ValueError("Duplicate genome")
    write(out / "relative_ids.tsv", [{"acc": r["acc"]} for r in ordered])
    hashes = genomes / "genomes.sha256"
    if hashes.is_file():
        by_id = {
            line.split()[1][:-4]: line.split()[0]
            for line in hashes.read_text().splitlines()
        }
        if all(row["acc"] in by_id for row in ordered):
            for row in ordered:
                row["genome_sha256"] = by_id[row["acc"]]
            write(out / "relatives.tsv", ordered)
    print("Assemblies", len(ordered), "genera", len(genera))


def audit(panel: Path, calls: Path, out: Path) -> None:
    related = join(panel, calls)
    index = {r["acc"]: r for r in read(HERE / "calls.tsv")}
    primary = [r for r in related if r["scope"] == "primary"]
    if {r["acc"] for r in primary} != {r["acc"] for r in read(HERE / "carriers.tsv")}:
        raise ValueError("Unexpected overlap with primary panel")
    for row in primary:
        if any(row[k] != v for k, v in index[row["acc"]].items()):
            raise ValueError("Discrepant call for " + row["acc"])
    results = []
    for r in primary:
        remaining = [
            z for z in related if z["species"] == r["species"] and z["acc"] != r["acc"]
        ]
        eligible = [
            z
            for z in remaining
            if float(z["completeness"]) >= 90
            and z["sample"] not in (r["sample"], "na", "")
        ]
        match = [z for z in eligible if z["linked"] == "1" and z["se"] == "0"]
        results.append(
            {
                "acc": r["acc"],
                "species": r["species"],
                "linked": r["linked"],
                "other_assemblies": len(remaining),
                "other_high_completeness": len(eligible),
                "other_osc": sum(int(z["osc"]) for z in eligible),
                "other_u32": sum(float(z["u_bits"]) >= 450 for z in eligible),
                "other_se": sum(int(z["se"]) for z in eligible),
                "other_linked_no_se": len(match),
                "other_project_linked_no_se": sum(
                    z["project"] not in (r["project"], "na", "") for z in match
                ),
                "linked_matches": ",".join(z["acc"] for z in match),
            }
        )
    write(out / "same_species.tsv", results)
    print(
        "Assembly categories",
        Counter((r["category"], r["type_material"]) for r in related),
    )
    print("Assemblies by scope", Counter(r["scope"] for r in related))
    for k in (
        "other_assemblies",
        "other_high_completeness",
        "other_se",
        "other_linked_no_se",
        "other_project_linked_no_se",
    ):
        print(
            k,
            "species",
            sum(r[k] > 0 for r in results),
            "if primary linked",
            sum(r[k] > 0 and r["linked"] == "1" for r in results),
        )
    others = [
        r
        for r in related
        if r["scope"] == "other species"
        and r["rep"] == "t"
        and float(r["completeness"]) >= 90
    ]
    print(
        "Other high-completeness representatives (cyclase, U32, SE)",
        Counter((r["osc"], int(float(r["u_bits"]) >= 450), r["se"]) for r in others),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--meta", type=Path, help="GTDB bac120_metadata_r232.tsv.gz")
    p.add_argument("--genomes", type=Path, default=Path("genomes"))
    p.add_argument("--panel", type=Path, default=HERE / "relatives.tsv")
    p.add_argument("--calls", type=Path, default=HERE / "relative_calls.tsv")
    args = p.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    if args.meta:
        build(args.meta, args.genomes, args.out)
    else:
        audit(args.panel, args.calls, args.out)
