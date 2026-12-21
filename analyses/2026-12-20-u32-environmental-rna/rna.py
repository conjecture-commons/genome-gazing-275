"""Replay the environmental RNA screen. Stores alignment counts and coordinates only."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
from collections import Counter, defaultdict
from pathlib import Path

import mappy as mp

HERE = Path(__file__).resolve().parent
ZOD = "Zodletone"
RAN = "Rantoul"
FIELDS = [
    "run",
    "pair",
    "mate",
    "bin",
    "gene",
    "contig",
    "start",
    "end",
    "strand",
    "mapq",
    "match_bases",
    "block_length",
    "nm",
    "cigar",
]


def rows(p):
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(p, data, fields=None):
    with p.open("w") as f:
        w = csv.DictWriter(
            f, fieldnames=fields or list(data[0]), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(data)


def reference(site, root):
    assembly = rows(HERE / (site + ".tsv"))
    path = root / "competitors.fna"
    if path.exists():
        raise FileExistsError(f"Use a fresh output directory to build {path}")
    seen = set()
    with path.with_suffix(".part").open("wb") as target:
        for r in assembly:
            with gzip.open(root / "genomes" / (r["acc"] + ".fna.gz"), "rb") as f:
                data = f.read()
            if hashlib.sha256(data).hexdigest() != r["sha256"]:
                raise ValueError(r["acc"])
            prefix = b">" + r["bin"].encode() + b"|"
            total = 0
            for line in data.splitlines():
                if line.startswith(b">"):
                    name = line[1:].split()[0]
                    if name in seen:
                        raise ValueError(name)
                    seen.add(name)
                    target.write(prefix + name + b"\n")
                else:
                    total += len(line)
                    target.write(line + b"\n")
            if total != int(r["bases"]):
                raise ValueError(r["acc"])
    path.with_suffix(".part").replace(path)
    print("Verified", len(assembly), "assemblies and", len(seen), "contigs", flush=True)


def aligner(p):
    db = mp.Aligner(str(p), preset="sr", best_n=5, n_threads=4)
    if not db:
        raise ValueError(p)
    return db


def read_paths(r, root):
    paths = []
    for mate in (1, 2):
        p = root / (r["run"] + f"_{mate}.fastq")
        if r["site"] == ZOD:
            p = p.with_suffix(".fastq.gz")
            with p.open("rb") as f:
                if hashlib.file_digest(f, "md5").hexdigest() != r["md5_" + str(mate)]:
                    raise ValueError(p)
        elif not p.exists():
            p = root / r["run"] / p.name
        if not p.is_file():
            raise FileNotFoundError(p)
        paths.append(p)
    return paths


def read_pairs(r, root, selected=None):
    streams = [mp.fastx_read(str(p)) for p in read_paths(r, root)]
    found = set()
    i = 0
    for i, pair in enumerate(zip(*streams, strict=True), 1):
        if pair[0][0].split("/")[0] != pair[1][0].split("/")[0]:
            raise ValueError(i)
        if selected is not None:
            if i not in selected:
                continue
            found.add(i)
        yield i, pair
    if i != int(r["pairs"]):
        raise ValueError((r["run"], i))
    if selected is not None and found != selected:
        raise ValueError("Missing pair indices")


def hits(db, genes, run, pairs, unique_bin=None):
    targets = defaultdict(list)
    for g in genes:
        targets[(g["bin"], g["contig"])].append(g)
    counts = Counter()
    output = []
    for i, pair in pairs:
        bins = set()
        for mate, (_, seq, _) in enumerate(pair, 1):
            for h in db.map(seq):
                if not (
                    h.is_primary
                    and h.mapq >= 30
                    and h.mlen >= 0.95 * h.blen
                    and h.q_en - h.q_st >= 0.75 * len(seq)
                ):
                    continue
                b, ctg = (unique_bin, h.ctg) if unique_bin else h.ctg.split("|")
                bins.add(b)
                for g in targets.get((b, ctg), []):
                    lo = max(h.r_st, int(g["start"]) - 1)
                    hi = min(h.r_en, int(g["end"]))
                    if hi - lo < 60:
                        continue
                    values = [
                        run,
                        i,
                        mate,
                        b,
                        g["gene"],
                        ctg,
                        h.r_st + 1,
                        h.r_en,
                        h.strand,
                        h.mapq,
                        h.mlen,
                        h.blen,
                        h.NM,
                        h.cigar_str,
                    ]
                    output.append(dict(zip(FIELDS, values, strict=True)))
        for b in bins:
            counts[b] += 1
        if i % 1000000 == 0:
            print(run, i, "pairs processed", flush=True)
    return output, counts


def process(r, root, out):
    site = r["site"]
    genes = [g for g in rows(HERE / "targets.tsv") if g["site"] == site]
    run = r["run"]
    single = genes[0]["bin"] if site == ZOD else None
    ref = (
        root / "genomes" / (genes[0]["acc"] + ".fna.gz")
        if single
        else root / "competitors.fna"
    )
    result, counts = hits(aligner(ref), genes, run, read_pairs(r, root), single)
    write(out / (run + ".screen.tsv"), result, FIELDS)
    write(
        out / (run + ".counts.tsv"),
        [
            {"run": run, "bin": k, "bin_pairs": counts[k]}
            for k in sorted({g["bin"] for g in genes})
        ],
    )
    print(
        run,
        dict(counts) if single else {g["bin"]: counts[g["bin"]] for g in genes},
        len(result),
        "target alignments",
    )


def compete(root, out):
    genes = [g for g in rows(HERE / "targets.tsv") if g["site"] == ZOD]
    chosen = {}
    for r in rows(HERE / "runs.tsv"):
        if r["site"] != ZOD:
            continue
        run = r["run"]
        ix = {int(x["pair"]) for x in rows(out / (run + ".screen.tsv"))}
        chosen[run] = list(read_pairs(r, root, ix)) if ix else []
        print("Recovered", run, len(chosen[run]), "positive pairs", flush=True)
    db = aligner(root / "competitors.fna")
    for run, pairs in chosen.items():
        data, _ = hits(db, genes, run, pairs)
        write(out / (run + ".checked.tsv"), data, FIELDS)
        print(run, len({v["pair"] for v in data}), "pairs retained", flush=True)


def combine(out):
    src = []
    detail = []
    for r in rows(HERE / "runs.tsv"):
        run = r["run"]
        screen = rows(out / (run + ".screen.tsv"))
        counts = {x["bin"]: x["bin_pairs"] for x in rows(out / (run + ".counts.tsv"))}
        checked = rows(out / (run + ".checked.tsv")) if r["site"] == ZOD else screen
        for b, count in counts.items():
            src.append({"run": run, "bin": b, "screen_bin_pairs": count})
        for stage, data in [("screen", screen), ("checked", checked)]:
            if stage == "checked" and r["site"] != ZOD:
                continue
            detail.extend({"stage": stage, **x} for x in data)
    write(out / "background.tsv", src)
    write(out / "alignments.tsv", detail, ["stage", *FIELDS])
    summarize(out, out)


def summarize(source, out):
    detail = rows(source / "alignments.tsv")
    runs = rows(HERE / "runs.tsv")
    genes = rows(HERE / "targets.tsv")
    allowed = {
        (r["run"], g["bin"], g["gene"], stage)
        for r in runs
        for g in genes
        if g["site"] == r["site"]
        for stage in (("screen", "checked") if r["site"] == ZOD else ("screen",))
    }
    for d in detail:
        assert (d["run"], d["bin"], d["gene"], d["stage"]) in allowed
    background = {
        (r["run"], r["bin"]): int(r["screen_bin_pairs"])
        for r in rows(source / "background.tsv")
    }
    assert set(background) == {(r, b) for r, b, _, _ in allowed}
    table = []
    for r in runs:
        run = r["run"]
        for g in genes:
            if g["site"] != r["site"]:
                continue
            b = g["bin"]
            gene = g["gene"]
            screen = [
                x
                for x in detail
                if x["run"] == run and x["bin"] == b and x["gene"] == gene
            ]
            preliminary = {int(x["pair"]) for x in screen if x["stage"] == "screen"}
            assert len(preliminary) <= background[(run, b)] <= int(r["pairs"])
            stage = "checked" if r["site"] == ZOD else "screen"
            spans = defaultdict(list)
            covered = set()
            mates = defaultdict(set)
            length = int(g["end"]) - int(g["start"]) + 1
            for h in screen:
                if h["stage"] != stage:
                    continue
                i = int(h["pair"])
                s = int(h["start"])
                e = int(h["end"])
                assert h["contig"] == g["contig"] and 1 <= i <= int(r["pairs"])
                assert int(h["mapq"]) >= 30 and int(h["match_bases"]) >= 0.95 * int(
                    h["block_length"]
                )
                a = max(s, int(g["start"]))
                z = min(e, int(g["end"]))
                assert z - a + 1 >= 60
                spans[i].append((s, e))
                covered.update(range(a, z + 1))
                mates[i].add(int(h["mate"]))
            assert set(spans) <= preliminary
            bounds = {
                (min(s for s, e in v), max(e for s, e in v)) for v in spans.values()
            }
            table.append(
                {
                    "site": r["site"],
                    "run": run,
                    "pairs": r["pairs"],
                    "bin": b,
                    "gene": gene,
                    "screen_bin_pairs": background[(run, b)],
                    "screen_gene_pairs": len(preliminary),
                    "competitive_pairs": len(spans),
                    "both_mates": sum(m == {1, 2} for m in mates.values()),
                    "distinct_spans": len(bounds),
                    "positions": len(covered),
                    "length": length,
                }
            )
    if out:
        write(out / "summary.tsv", table)
    for r in table:
        print(
            *(
                r[k]
                for k in (
                    "run",
                    "bin",
                    "gene",
                    "competitive_pairs",
                    "distinct_spans",
                    "positions",
                )
            )
        )
    return table


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--root",
        type=Path,
        help="Site-specific directory containing genomes/ and reads",
    )
    parser.add_argument("--out", type=Path, default=Path("derived"))
    actions = parser.add_mutually_exclusive_group()
    actions.add_argument("--build", choices=[ZOD, RAN])
    actions.add_argument("--run")
    actions.add_argument("--compete", action="store_true")
    actions.add_argument("--combine", action="store_true")
    args = parser.parse_args()
    if (args.build or args.run or args.compete) and not args.root:
        parser.error("Supply --root")
    if args.build:
        reference(args.build, args.root)
    elif args.run:
        (r,) = (v for v in rows(HERE / "runs.tsv") if v["run"] == args.run)
        args.out.mkdir(parents=True, exist_ok=True)
        process(r, args.root, args.out)
    elif args.compete:
        compete(args.root, args.out)
    elif args.combine:
        combine(args.out)
    else:
        result = summarize(HERE, None)
        assert [{k: str(v) for k, v in row.items()} for row in result] == rows(
            HERE / "summary.tsv"
        )
        print("All deposited counts agree")
