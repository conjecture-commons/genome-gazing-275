"""Compare the reference U32 backbone with four AlphaFold DB models.

Align chains in both orders. Keep both normalizations because chain lengths differ.
The global alignments say nothing by themselves about metal occupancy or substrates.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
from pathlib import Path
from urllib.request import urlopen

import numpy as np
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from tmtools import tm_align

HERE = Path(__file__).resolve().parent
MODELS = {
    "squalene": "9653b3088bd551cdd352ab4919e05a7b7ed07663d00a9d085155665b0e2f3157",
    "apo": "cf735a5cb6bf65e39275757f8bd8dd98663a424c603d1f6b91a058c00d137347",
}


def read(p: Path) -> list[dict]:
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(p: Path, data: list[dict]) -> None:
    with p.open("w") as f:
        w = csv.DictWriter(
            f, fieldnames=list(data[0]), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(data)


def trace(p: Path, digest: str) -> tuple[str, np.ndarray, np.ndarray]:
    if hashlib.sha256(p.read_bytes()).hexdigest() != digest:
        raise ValueError("Model digest mismatch: " + p.name)
    chain = PDBParser(QUIET=True).get_structure("model", p)[0]["A"]
    residues = [r for r in chain if r.id[0] == " "]
    assert [r.id[1] for r in residues] == list(range(1, len(residues) + 1))
    sequence = seq1("".join(r.resname for r in residues))
    ca = np.array([r["CA"].coord for r in residues], dtype=np.float64)
    quality = np.array([r["CA"].bfactor for r in residues])
    return sequence, np.rint(1000 * ca).astype(np.int64), quality


def offsets(seq: str, paths: dict[str, Path]) -> list[dict]:
    records = [{"position": i + 1} for i in range(len(seq))]
    for state, path in paths.items():
        sx, ca, _ = trace(path, MODELS[state])
        if not sx == seq:
            raise ValueError("Reference sequence mismatch")
        for row, xyz in zip(records, ca - ca[0], strict=True):
            for axis, value in zip("xyz", xyz, strict=True):
                row[state + "_" + axis] = int(value)
    return records


def compare(seq: str, records: list[dict], cache: Path) -> list[dict]:
    assert [int(r["position"]) for r in records] == list(range(1, len(seq) + 1))
    out = []
    for model in read(HERE / "controls.tsv"):
        acc = model["accession"]
        path = cache / (acc + ".pdb")
        url = "https://alphafold.ebi.ac.uk/files/AF-" + acc + "-F1-model_v6.pdb"
        assert url == model["url"]
        if not path.exists():
            with urlopen(url, timeout=45) as req:
                data = req.read()
            if hashlib.sha256(data).hexdigest() != model["model_sha256"]:
                raise ValueError("Unexpected AlphaFold DB download")
            path.write_bytes(data)
        sy, cy, conf = trace(path, model["model_sha256"])
        assert len(sy) == int(model["length"])
        for cutoff in [0, 70]:
            ok = conf >= cutoff
            y = np.array(cy[ok] / 1000, dtype=np.float64)
            ys = "".join(s for s, keep in zip(sy, ok, strict=True) if keep)
            for state in MODELS:
                x = (
                    np.array(
                        [[int(r[state + "_" + k]) for k in "xyz"] for r in records],
                        dtype=np.float64,
                    )
                    / 1000
                )
                for reverse in (False, True):
                    if reverse:
                        a = tm_align(y, x, ys, seq)
                        ref_score, other_score = a.tm_norm_chain2, a.tm_norm_chain1
                        p, q = a.seqyA, a.seqxA
                    else:
                        a = tm_align(x, y, seq, ys)
                        ref_score, other_score = a.tm_norm_chain1, a.tm_norm_chain2
                        p, q = a.seqxA, a.seqyA
                    assert p.replace("-", "") == seq and q.replace("-", "") == ys
                    paired = sum(
                        i != "-" and j != "-" for i, j in zip(p, q, strict=True)
                    )
                    assert paired == a.seqM.count(":") + a.seqM.count(".")
                    out.append(
                        {
                            "state": state,
                            "reference_length": len(seq),
                            "control": model["protein"],
                            "accession": acc,
                            "plddt_min": cutoff,
                            "control_length": len(ys),
                            "first_input": "control" if reverse else "reference",
                            "paired": paired,
                            "tm_reference": f"{ref_score:.5f}",
                            "tm_control": f"{other_score:.5f}",
                            "rmsd_A": f"{a.rmsd:.3f}",
                        }
                    )
    return out


def summarize(out: list[dict]) -> None:
    for name in ["UbiU", "UbiV", "TrhP", "RlhA"]:
        group = [r for r in out if r["control"] == name]
        if (
            len({(r["state"], int(r["plddt_min"]), r["first_input"]) for r in group})
            != 8
            or len(group) != 8
        ):
            raise ValueError("Incomplete alignment grid")
        (primary,) = (
            r
            for r in group
            if r["state"] == "squalene"
            and int(r["plddt_min"]) == 0
            and r["first_input"] == "reference"
        )
        values = [float(r["tm_reference"]) for r in group]
        print(
            name,
            "reference normalized",
            primary["tm_reference"],
            "range",
            min(values),
            max(values),
            "control normalized",
            primary["tm_control"],
        )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--cache",
        type=Path,
        help="Directory for the four AlphaFold DB controls. Omit for summary only.",
    )
    parser.add_argument("--out", type=Path, default=Path("derived"))
    parser.add_argument("--squalene", type=Path)
    parser.add_argument("--apo", type=Path)
    args = parser.parse_args()
    if bool(args.squalene) != bool(args.apo):
        parser.error("Provide both archived Boltz PDB files or neither")
    seq = "".join(r["reference"] for r in read(HERE / "positions.tsv"))
    if args.apo or args.cache:
        args.out.mkdir(exist_ok=True, parents=True)
    if args.apo:
        records = offsets(seq, {"squalene": args.squalene, "apo": args.apo})
        write(args.out / "backbones.tsv", records)
    else:
        records = read(HERE / "backbones.tsv")
    if args.cache:
        args.cache.mkdir(exist_ok=True, parents=True)
        out = compare(seq, records, args.cache)
        write(args.out / "folds.tsv", out)
    else:
        out = read(HERE / "folds.tsv")
    summarize(out)


if __name__ == "__main__":
    main()
