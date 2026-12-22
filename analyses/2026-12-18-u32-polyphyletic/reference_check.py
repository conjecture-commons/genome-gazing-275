"""Record repeated reference labels in a retained phylogeny input. Requires Python 3.11+."""

import csv
import hashlib
import sys
from pathlib import Path


def audit(fasta: Path, output: Path) -> None:
    """Summarize exact amino acid strings, without removing tips or rebuilding the tree."""
    entries = {}
    name = ""
    for line in fasta.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            if name in entries:
                raise ValueError("Duplicate label")
            entries[name] = ""
        elif line.strip():
            entries[name] += line.strip()
    ref = "JUD81__U32_3633"
    if not entries.get(ref):
        raise ValueError("Missing reference")
    with output.open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(
            [
                "records",
                "distinct_sequences",
                "reference_match",
                "length_aa",
                "sequence_sha256",
            ]
        )
        for key, value in entries.items():
            if value == entries[ref]:
                w.writerow(
                    [
                        len(entries),
                        len(set(entries.values())),
                        key,
                        len(value),
                        hashlib.sha256(value.encode()).hexdigest(),
                    ]
                )


if __name__ == "__main__":
    audit(Path(sys.argv[1]), Path(sys.argv[2]))
