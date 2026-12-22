"""Measure predicted protein contacts and ligand geometry in one Boltz model, without fitting."""

from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import math
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
# One-based SMILES order from u32_sf4_squalene.yaml in the structure contribution.
# This PDB stores ascending ligand serials in SMILES order; check the carbon graph.
ALKENES = [(2, 4), (7, 9), (12, 14), (17, 18), (22, 23), (27, 28)]
BRANCHES = {3: 2, 8: 7, 13: 12, 19: 18, 24: 23, 30: 28}
COORD1 = (181, 185, 191, 215)
COORD2 = (359, 364, 367, 370)


def csvout(path: Path, rows: list[dict]) -> None:
    with path.open("w") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def measure(path: Path, out: Path) -> None:
    print("PDB SHA256", hashlib.sha256(path.read_bytes()).hexdigest())
    coords = {}
    atoms = {}
    groups = defaultdict(list)
    edges = set()
    for line in path.read_text().splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            serial = int(line[6:11])
            coords[serial] = tuple(float(line[i : i + 8]) for i in (30, 38, 46))
            chain = line[21]
            atoms[serial] = (line[12:16].strip(), line[17:20].strip(), int(line[22:26]))
            groups[chain].append(serial)
        if line.startswith("CONECT"):
            ids = list(map(int, line[6:].split()))
            for j in ids[1:]:
                edges.add(tuple(sorted((ids[0], j))))
    carbons = sorted(groups["D"])
    if len(carbons) != 30 or not all(atoms[k][0].startswith("C") for k in carbons):
        raise ValueError("Unexpected ligand")
    main = [i for i in range(1, 31) if i not in BRANCHES]
    expected = {
        tuple(sorted(e))
        for e in list(itertools.pairwise(main)) + list(BRANCHES.items())
    }
    actual = {
        (carbons.index(i) + 1, carbons.index(j) + 1)
        for i, j in edges
        if i in carbons and j in carbons
    }
    if actual != expected:
        raise ValueError("Ligand atom order differs")
    fe = {c: [i for i in groups[c] if atoms[i][0].startswith("FE")] for c in "BC"}
    if any(len(v) != 4 for v in fe.values()):
        raise ValueError("Unexpected clusters")

    def dist(i: int, j: int) -> float:
        return math.dist(coords[i], coords[j])

    def closest(ids: list, others: list) -> float:
        return min(dist(i, j) for i in ids for j in others)

    res = defaultdict(list)
    for i in groups["A"]:
        res[atoms[i][2]].append(i)
    if max(res) != 425:
        raise ValueError("Reference length changed")
    keep = set(carbons + fe["B"] + fe["C"])
    sites = []
    for c, idx in [("B", COORD1), ("C", COORD2)]:
        for p in idx:
            donors = [i for i in res[p] if atoms[i][0] in ("SG", "ND1", "NE2")]
            keep.update(donors)
            d, i, j = min((dist(i, j), i, j) for i in donors for j in fe[c])
            sites.append(
                {
                    "cluster": c,
                    "position": p,
                    "residue": atoms[i][1],
                    "donor": atoms[i][0],
                    "iron": atoms[j][0],
                    "distance_A": round(d, 3),
                }
            )
    csvout(out / "coordination.tsv", sites)
    data = []
    for k, (i, j) in enumerate(ALKENES, 1):
        pair = [carbons[i - 1], carbons[j - 1]]
        data.append(
            {
                "bond": k,
                "position": "terminal" if k in [1, 6] else "internal",
                "atoms": "-".join(atoms[z][0] for z in pair),
                "bond_A": round(dist(*pair), 3),
                "nearest_Fe_B_A": round(closest(pair, fe["B"]), 3),
                "nearest_Fe_C_A": round(closest(pair, fe["C"]), 3),
            }
        )
    csvout(out / "alkenes.tsv", data)
    contacts = []
    for p, ids in sorted(res.items()):
        d = closest(ids, carbons)
        if d <= 4.5:
            keep.add(min(ids, key=lambda i: closest([i], carbons)))
            contacts.append(
                {"position": p, "residue": atoms[ids[0]][1], "min_A": round(d, 3)}
            )
    csvout(out / "contacts.tsv", contacts)
    origin = coords[fe["B"][0]]
    reduced = []
    for chain in "ABCD":
        for i in sorted(keep.intersection(groups[chain])):
            reduced.append(
                {
                    "chain": chain,
                    "index": carbons.index(i) + 1 if chain == "D" else atoms[i][2],
                    "name": atoms[i][0],
                    "residue": atoms[i][1],
                    **{
                        k: round(coords[i][j] - origin[j], 3)
                        for j, k in enumerate(("dx_A", "dy_A", "dz_A"))
                    },
                }
            )
    csvout(out / "offsets.tsv", reduced)
    print(
        "Ligand contacts",
        len(contacts),
        "ligand atoms within 4.5 A",
        sum(closest([c], groups["A"]) <= 4.5 for c in carbons),
    )
    print("Fe-to-Fe across clusters", round(closest(fe["B"], fe["C"]), 3))


def replay(d: Path) -> None:
    """Check the reported distances using the reduced, translated atom positions."""
    with (d / "offsets.tsv").open() as f:
        offsets = list(csv.DictReader(f, delimiter="\t"))
    xyz = {
        (r["chain"], int(r["index"]), r["name"]): tuple(
            float(r[k]) for k in ("dx_A", "dy_A", "dz_A")
        )
        for r in offsets
    }
    ligand = {k[1]: k for k in xyz if k[0] == "D"}
    if set(ligand) != set(range(1, 31)):
        raise ValueError("Incomplete ligand")

    def check(value: str, group1: list, group2: list) -> None:
        actual = min(math.dist(xyz[i], xyz[j]) for i in group1 for j in group2)
        if abs(actual - float(value)) > 0.000501:
            raise ValueError((value, actual))

    with (d / "alkenes.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    for r, (a, b) in zip(rows, ALKENES, strict=True):
        check(r["bond_A"], [ligand[a]], [ligand[b]])
        for chain in "BC":
            check(
                r["nearest_Fe_" + chain + "_A"],
                [ligand[a], ligand[b]],
                [k for k in xyz if k[0] == chain],
            )
    with (d / "contacts.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            check(
                r["min_A"],
                [k for k in xyz if k[:2] == ("A", int(r["position"]))],
                list(ligand.values()),
            )
    with (d / "coordination.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            check(
                r["distance_A"],
                [("A", int(r["position"]), r["donor"])],
                [k for k in xyz if k[0] == r["cluster"]],
            )
    print("Offset check passed for all reported distances")


def summarize(d: Path) -> None:
    replay(d)
    with (d / "alkenes.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    for role in ("terminal", "internal"):
        print(role, [float(r["nearest_Fe_B_A"]) for r in rows if r["position"] == role])
    with (d / "contacts.tsv").open() as f:
        contacts = list(csv.DictReader(f, delimiter="\t"))
    with (d / "positions.tsv").open() as f:
        pos = {r["position"]: r for r in csv.DictReader(f, delimiter="\t")}
    print(
        "Contact sites",
        len(contacts),
        "invariant",
        sum(
            len(set(pos[r["position"]]["group0"] + pos[r["position"]]["group1"])) == 1
            for r in contacts
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdb", type=Path)
    parser.add_argument("--out", type=Path, default=Path("derived"))
    args = parser.parse_args()
    if args.pdb:
        args.out.mkdir(exist_ok=True, parents=True)
        measure(args.pdb, args.out)
        summarize(args.out)
    else:
        summarize(HERE)
