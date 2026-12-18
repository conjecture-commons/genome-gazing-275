"""Screen one shard of assemblies for triterpenoid cyclase / squalene epoxidase / U32.

For each assembly: fetch genomic FASTA, call genes with pyrodigal, search a Pfam
panel with pyhmmer, record best score per profile, and save hits of interest.
"""
import io, json, os, re, sys, time, zipfile, urllib.request, urllib.parse
import pyrodigal, pyhmmer
from pyhmmer.easel import TextSequence, Alphabet
from pyhmmer.plan7 import HMMFile

D = os.environ.get("CONJ_SCRATCH", ".")
SHARD = int(sys.argv[1]); NSHARD = int(sys.argv[2])
CPUS = int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))
BATCH = 40
DL = "https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/accession/{}/download"
dec = lambda x: x.decode() if isinstance(x, bytes) else str(x)

rows = [l.rstrip("\n").split("\t") for l in open(f"{D}/in/accessions.tsv")][1:]
mine = [r for i, r in enumerate(rows) if i % NSHARD == SHARD]
print(f"shard {SHARD}/{NSHARD}: {len(mine)} assemblies", flush=True)

alpha = Alphabet.amino()
with HMMFile(f"{D}/in/panel.hmm") as hf:
    HMMS = list(hf)
PROFILES = [dec(h.name) for h in HMMS]
KEEP = {"SQHop_cyclase_C", "SE", "Peptidase_U32", "FA_hydroxylase"}

out = open(f"{D}/out/screen_{SHARD:03d}.tsv", "w", buffering=1)
out.write("accession\tphylum\torganism\tlevel\tcompleteness\tnproteins\t" +
          "\t".join(PROFILES) + "\tcyclase_id\tcyclase_len\tDCTAE\tDxDD\tu32_id\tu32_len\n")
faa = open(f"{D}/out/hits_{SHARD:03d}.faa", "w", buffering=1)
meta = {r[0]: r for r in mine}

def fetch(accs):
    url = DL.format(",".join(accs)) + "?" + urllib.parse.urlencode(
        {"include_annotation_type": "GENOME_FASTA"})
    req = urllib.request.Request(url, headers={"User-Agent": "research-client"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=600) as r:
                return zipfile.ZipFile(io.BytesIO(r.read()))
        except Exception as exc:
            if attempt == 3:
                print(f"  FETCH FAIL {accs[0]}..: {type(exc).__name__}", flush=True)
                return None
            time.sleep(8 * (attempt + 1))

done = 0
for b0 in range(0, len(mine), BATCH):
    accs = [r[0] for r in mine[b0:b0 + BATCH]]
    zf = fetch(accs)
    if zf is None:
        continue
    byacc = {}
    for n in zf.namelist():
        if n.endswith(".fna"):
            m = re.search(r"(GC[AF]_\d+\.\d+)", n)
            if m:
                byacc.setdefault(m.group(1), []).append(n)
    for acc, names in byacc.items():
        try:
            seqs, cur = [], []
            for n in names:
                for line in io.TextIOWrapper(zf.open(n), "utf-8"):
                    if line.startswith(">"):
                        if cur:
                            seqs.append("".join(cur)); cur = []
                    else:
                        cur.append(line.strip())
                if cur:
                    seqs.append("".join(cur)); cur = []
            seqs = [s for s in seqs if len(s) > 500]
            if not seqs:
                continue
            gf = pyrodigal.GeneFinder(meta=False)
            try:
                gf.train(*seqs)
            except Exception:
                gf = pyrodigal.GeneFinder(meta=True)
            prots, raw = [], {}
            for ci, s in enumerate(seqs):
                for gi, g in enumerate(gf.find_genes(s), 1):
                    pid = f"{acc}|c{ci}_{gi}"
                    aa = g.translate().rstrip("*")
                    raw[pid] = aa
                    prots.append(TextSequence(name=pid.encode(), sequence=aa).digitize(alpha))
            best = {}
            for hits in pyhmmer.hmmsearch(HMMS, prots, E=1e-5, cpus=CPUS):
                q = dec(hits.query.name)
                top = sorted(hits, key=lambda x: -x.score)
                if top:
                    best[q] = (dec(top[0].name), round(top[0].score, 1))
                    if q in KEEP:
                        for h in top[:3]:
                            nm = dec(h.name)
                            faa.write(f">{nm} {q} {h.score:.1f}\n{raw[nm]}\n")
            cyc = best.get("SQHop_cyclase_C")
            u32 = best.get("Peptidase_U32")
            cseq = raw.get(cyc[0], "") if cyc else ""
            md = meta.get(acc, [acc, "", "", "", "", "", ""])
            out.write("\t".join([
                acc, md[1], md[2][:60], md[3], md[4], str(len(prots)),
                *[str(best.get(p, ("", ""))[1]) if p in best else "" for p in PROFILES],
                cyc[0] if cyc else "", str(len(cseq)),
                str("DCTAE" in cseq), str(bool(re.search(r"D.DD", cseq))),
                u32[0] if u32 else "", str(len(raw.get(u32[0], "")) if u32 else 0),
            ]) + "\n")
            done += 1
        except Exception as exc:
            print(f"  ERR {acc}: {type(exc).__name__}: {exc}", flush=True)
    zf.close()
    print(f"  shard {SHARD}: {done}/{len(mine)}", flush=True)
    time.sleep(1.0)
out.close(); faa.close()
print(f"shard {SHARD} DONE: {done} assemblies screened", flush=True)
