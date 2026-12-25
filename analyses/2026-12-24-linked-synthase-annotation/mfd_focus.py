"""Sensitivity to including the highest scoring reviewed CrtB matches and reducing redundancy."""

import gzip
import subprocess
from pathlib import Path

import pyfamsa
from Bio import SeqIO

root = Path("results/fen-gap")
seq = {
    r.id: str(r.seq)
    for r in SeqIO.parse(root / "untrimmed.faa", "fasta")
    if not r.id.startswith(("MFDlike", "other"))
    or any(
        x in r.id
        for x in [
            "963723955",
            "963824555",
            "963782545",
            "003136095",
            "964616265",
            "963737265",
            "003142855",
            "963755125",
            "003161835",
            "017881245",
        ]
    )
}
with gzip.open("results/u32-next/cache/swiss.faa.gz", "rt") as f:
    for l in f:
        if l.startswith(">"):
            a = l.split("|")[1]
            k = (
                "CrtB_" + a
                if a
                in [
                    "P17056",
                    "P54905",
                    "P54975",
                    "P22872",
                    "P17056",
                    "P37294",
                    "P54977",
                ]
                else None
            )
            if k:
                seq[k] = ""
        elif k:
            seq[k] += l.strip()
aln = pyfamsa.Aligner(threads=1).align(
    [pyfamsa.Sequence(k.encode(), s.encode()) for k, s in sorted(seq.items())]
)
m = {r.id.decode(): r.sequence.decode() for r in aln}
keep = [i for i, col in enumerate(zip(*m.values())) if col.count("-") <= len(m) * 0.35]
with (root / "focus.faa").open("w") as f:
    for k, s in m.items():
        print(">" + k, "".join(s[i] for i in keep), sep="\n", file=f)
with (root / "cache/focus.log").open("w") as f:
    subprocess.run(
        [
            str(next(Path("results/u32-next/cache").glob("iqtree-*/bin/iqtree2"))),
            "-s",
            str(root / "focus.faa"),
            "-m",
            "LG+G4",
            "-B",
            "1000",
            "-seed",
            "275",
            "-T",
            "4",
            "-redo",
        ],
        stdout=f,
        stderr=subprocess.STDOUT,
        check=True,
    )
