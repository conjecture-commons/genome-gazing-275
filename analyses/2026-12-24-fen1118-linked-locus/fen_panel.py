import csv
import hashlib
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pyhmmer as hm
from Bio import SeqIO
from fen_fetch import ids, root

sys.path.insert(
    0, str(Path("contrib/analyses/2026-12-20-reference-u32-association").resolve())
)
from screen import digitize, label, proteins

tax = {
    l.split()[0][3:]: l.split("\t")[1].split(";")[-1][3:]
    for l in (root / "family.tsv").read_text().splitlines()
}
cache = root / "cache"
seed = next(
    str(r.seq)
    for r in SeqIO.parse(
        "results/u32-next/cache/proteomes/GCA_963677705.1.faa", "fasta"
    )
    if r.id.endswith("|c0_3633")
)


def run(acc):
    path = cache / (acc + ".fna.gz")
    raw, coords = proteins(path)
    with (cache / (acc + ".faa")).open("w") as f:
        for k, s in raw.items():
            print(">" + acc + "|" + k, s, sep="\n", file=f)
    targets = [digitize(k, s) for k, s in raw.items()]
    profiles = []
    for pf in ["PF13243", "PF08491"]:
        with hm.plan7.HMMFile("results/u32-audit/references/" + pf + ".hmm") as h:
            profiles.append(h.read())
    results = [
        next(hm.phmmer([digitize("U", seed)], targets, cpus=1, Z=1000000, E=100)),
        *hm.hmmsearch(profiles, targets, cpus=1, E=1e-5),
    ]
    hits = []
    for kind, res, threshold in zip(["U", "OSC", "SE"], results, [450, 100, 30]):
        for i, h in enumerate(res):
            if not h.reported:
                continue
            k = label(h.name)
            s = raw[k]
            motif = next((m for m in ("DCTAE", "DTTAE") if m in s), "")
            ok = h.score >= threshold and (kind != "OSC" or bool(motif))
            if i < 3 or ok:
                hits.append(
                    [
                        acc,
                        kind,
                        k,
                        round(h.score, 2),
                        int(ok),
                        len(s),
                        motif,
                        *coords[k],
                        hashlib.sha256(s.encode()).hexdigest(),
                    ]
                )
    return hits


if __name__ == "__main__":
    with ProcessPoolExecutor(8) as pool, (root / "hits.tsv").open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(
            [
                "acc",
                "kind",
                "gene",
                "bits",
                "pass",
                "aa",
                "motif",
                "contig",
                "start",
                "end",
                "strand",
                "size",
                "sha256",
            ]
        )
        for rows in pool.map(run, sorted(ids)):
            w.writerows(rows)
