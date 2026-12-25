import csv
import gzip
import json
import zipfile
from collections import defaultdict

from fen_panel import SeqIO, cache, digitize, hm, ids, label, root, tax


def write(name, fields, rows):
    with (root / name).open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(fields.split())
        w.writerows(rows)


meta = {}
for p in sorted(cache.glob("group*.zip")):
    for line in (
        zipfile.ZipFile(p)
        .read("ncbi_dataset/data/assembly_data_report.jsonl")
        .splitlines()
    ):
        r = json.loads(line)
        a = r["assemblyInfo"]
        b = a["biosample"]
        meta[r["accession"]] = [
            a["assemblyName"],
            b["accession"],
            b.get("collectionDate"),
            b.get("geoLocName"),
            b.get("isolationSource"),
        ]
hits = defaultdict(dict)
for r in csv.DictReader((root / "hits.tsv").open(), delimiter="\t"):
    if r["pass"] == "1":
        hits[r["acc"]][r["kind"]] = r
ref = "GCA_963824555.1"
seeds = [
    digitize(r.id.split("|")[1], str(r.seq))
    for r in SeqIO.parse(cache / (ref + ".faa"), "fasta")
    if 316 <= int(r.id.split("_")[-1]) <= 326 and "|c0_" in r.id
]
rows = []
flanks = []
with (cache / "dna.fa").open("w") as f, (cache / "se_query.faa").open("w") as q:
    for a in sorted(ids):
        h = hits[a]
        with gzip.open(cache / (a + ".fna.gz"), "rt") as stream:
            dna = {r.id: str(r.seq) for r in SeqIO.parse(stream, "fasta")}
        for k, s in dna.items():
            print(">" + a + "|" + k, s, sep="\n", file=f)
        triple = len(h) == 3 and len({t["contig"] for t in h.values()}) == 1
        info = [""] * 5
        if triple:
            start = min(int(t["start"]) for t in h.values())
            end = max(int(t["end"]) for t in h.values())
            s = dna[h["U"]["contig"]]
            info = [
                end - start + 1,
                sum(x not in "ACGT" for x in s[start - 1 : end]),
                min(start - 1, len(s) - end),
                len({t["strand"] for t in h.values()}) == 1,
                int(h["SE"]["aa"]),
            ]
        rows.append(
            [
                a,
                tax[a],
                *meta[a],
                *[h.get(k, {}).get("gene", "") for k in ("U", "OSC", "SE")],
                int(triple),
                *info,
            ]
        )
        if not tax[a].startswith("Fen-1118 "):
            continue
        raw = {
            r.id.split("|")[1]: str(r.seq)
            for r in SeqIO.parse(cache / (a + ".faa"), "fasta")
        }
        if "SE" in h and int(h["SE"]["aa"]) >= 400:
            print(">" + a, raw[h["SE"]["gene"]], sep="\n", file=q)
        targets = [digitize(k, s) for k, s in raw.items()]
        for result in hm.phmmer(seeds, targets, cpus=3, E=1e-8):
            for i, t in enumerate(result):
                if t.reported and i < 2:
                    k = label(t.name)
                    al = t.best_domain.alignment
                    flanks.append(
                        [
                            a,
                            label(result.query.name),
                            i + 1,
                            k,
                            len(raw[k]),
                            round(t.score, 1),
                            t.evalue,
                            al.hmm_from,
                            al.hmm_to,
                        ]
                    )
write(
    "panel.tsv",
    "acc tax bin sample date country source U OSC SE triple span_bp ambiguous nearest_end_bp same_strand SE_aa",
    rows,
)
write("context.tsv", "acc query rank gene aa bits E query_start query_end", flanks)
