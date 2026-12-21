"""Compare annotated NCBI CDS boundaries with called fusion coordinates."""

import csv
import hashlib
import io
import sys
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path

F = Path(sys.argv[1])
rows = [
    r
    for r in csv.DictReader((F / "dual.tsv").read_text().splitlines(), delimiter="\t")
    if int(r["DCTAE"]) and float(r["OSC_score"]) >= 100
]
with open(F / "annotations.tsv", "w") as out:
    w = csv.writer(out, delimiter="\t", lineterminator="\n")
    w.writerow(["acc", "status", "coordinates", "protein", "gff_sha256"])
    for offset in range(0, len(rows), 6):
        batch = rows[offset : offset + 6]
        url = (
            "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/"
            + ",".join(r["acc"] for r in batch)
            + "/download?include_annotation_type=GENOME_GFF"
        )
        with urllib.request.urlopen(url, timeout=90) as h:
            z = zipfile.ZipFile(io.BytesIO(h.read()))
        for r in batch:
            a = r["acc"]
            files = [
                p for p in z.namelist() if "/" + a + "/" in p and p.endswith(".gff")
            ]
            if not files:
                w.writerow([a, "no_gff", "", "", ""])
                continue
            data = z.read(files[0])
            digest = hashlib.sha256(data).hexdigest()
            l, b = int(r["start"]), int(r["end"])
            found = []
            for line in data.decode().splitlines():
                x = line.split("\t")
                if (
                    len(x) != 9
                    or x[0] != r["contig"]
                    or x[2] != "CDS"
                    or x[6] != ("+" if r["strand"] == "1" else "-")
                ):
                    continue
                i, j = int(x[3]), int(x[4])
                if i > b or j < l:
                    continue
                d = dict(t.split("=", 1) for t in x[8].split(";") if "=" in t)
                found.append(
                    (
                        "exact"
                        if (l, b) == (i, j)
                        else "spans"
                        if i <= l + 120 and j >= b - 120
                        else "overlap",
                        str(i) + "-" + str(j),
                        d.get("protein_id", ""),
                    )
                )
            if not found:
                found = [("no_overlap", "", "")]
            for rec in found:
                w.writerow([a, *rec, digest])
            print(a, found, flush=True)
