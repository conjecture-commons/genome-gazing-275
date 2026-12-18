"""Assemble the U32 sequence set for the phylogeny: published subfamily
references plus U32 proteins from three classes of genome in our screen."""
import os
import glob, json, random, re, sys, time, urllib.request

D = os.environ.get("CONJ_SCRATCH", ".")
random.seed(11)

# ---- published reference sequences -------------------------------------
# E. coli paralogs = the four functionally characterised members.
# Pelosi 2019 Fig.7 representatives for Kimura 2017 subfamilies PepU32#1-#6.
# Plus the two collagenase-annotated proteins (Kimura: PrtC in #4, HP0169 in #2).
REFS = {
    "UbiU_Ecoli":       ("acc", "P45527"),
    "UbiV_Ecoli":       ("acc", "P45475"),
    "TrhP_Ecoli":       ("acc", "P76403"),
    "RlhA_Ecoli":       ("acc", "P76104"),
    "PepU32-1_Firm":    ("unisave", "R7JPV1"),
    "PepU32-2_Clost":   ("unisave", "R6XKQ3"),
    "PepU32-3_Entero":  ("acc", "S1NZZ5"),
    "PepU32-4_Eury":    ("acc", "H1YXA1"),
    "PepU32-5_Lacto":   ("acc", "H3NJ45"),
    "PepU32-6_Bacter":  ("unisave", "D5MIQ1"),
    "PrtC_Pgingivalis": ("acc", "P59916"),
    "TrhP_Hpylori":     ("acc", "P56113"),
}

def fetch(url):
    req = urllib.request.Request(url, headers={"User-Agent": "research-client"})
    for a in range(4):
        try:
            with urllib.request.urlopen(req, timeout=90) as r:
                return r.read().decode()
        except Exception:
            if a == 3: return ""
            time.sleep(3 * (a + 1))

def seq_from_fasta(txt):
    out, started = [], False
    for line in txt.splitlines():
        if line.startswith(">"):
            if started: break
            started = True; continue
        if started: out.append(line.strip())
    return "".join(out)

refs = {}
for name, (kind, acc) in REFS.items():
    if kind == "acc":
        t = fetch(f"https://rest.uniprot.org/uniprotkb/search?query=accession:{acc}&format=fasta")
    else:
        t = fetch(f"https://rest.uniprot.org/unisave/{acc}?format=fasta&versions=1")
    s = seq_from_fasta(t)
    if len(s) >= 120:
        refs[name] = s
        print(f"  ref {name:20s} {acc:8s} {len(s)} aa", flush=True)
    else:
        print(f"  ref {name:20s} {acc:8s} FAILED", flush=True)
print(f"references: {len(refs)}/{len(REFS)}")

# ---- classify genomes from the screen ----------------------------------
rows, hdr = [], None
for f in sorted(glob.glob(f"{D}/out/screen_*.tsv")):
    for line in open(f):
        p = line.rstrip("\n").split("\t")
        if p[0] == "accession": hdr = p; continue
        rows.append(p)
ix = {h: i for i, h in enumerate(hdr)}
def num(r, k):
    try: return float(r[ix[k]])
    except Exception: return None
def has(r, k, t=30.0):
    v = num(r, k); return v is not None and v >= t

osc = [r for r in rows
       if (num(r, "SQHop_cyclase_C") or 0) >= 100
       and r[ix["DCTAE"]] == "True"
       and r[ix["cyclase_len"]].isdigit() and int(r[ix["cyclase_len"]]) >= 550]
noSE   = {r[ix["u32_id"]]: r for r in osc if not has(r, "SE") and r[ix["u32_id"]]}
withSE = {r[ix["u32_id"]]: r for r in osc if has(r, "SE") and r[ix["u32_id"]]}
nocyc  = {r[ix["u32_id"]]: r for r in rows
          if (num(r, "SQHop_cyclase_C") or 0) < 100 and r[ix["u32_id"]]}
print(f"candidate U32 ids — noSE {len(noSE)}, withSE {len(withSE)}, background {len(nocyc)}")

# ---- pull the sequences ------------------------------------------------
want = set(noSE) | set(withSE) | set(nocyc)
seqs = {}
for f in sorted(glob.glob(f"{D}/out/hits_*.faa")):
    cur, keep = None, False
    for line in open(f):
        if line.startswith(">"):
            parts = line[1:].split()
            cur = parts[0]; prof = parts[1] if len(parts) > 1 else ""
            keep = prof == "Peptidase_U32" and cur in want and cur not in seqs
            if keep: seqs[cur] = []
        elif keep: seqs[cur].append(line.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}
seqs = {k: v for k, v in seqs.items() if 150 <= len(v) <= 1000}
print(f"U32 sequences recovered: {len(seqs)}")

def dedup(ids, cap):
    """Drop near-duplicates (same 70-residue head and tail), then cap."""
    seen, out = set(), []
    pool = [i for i in ids if i in seqs]
    random.shuffle(pool)
    for i in pool:
        s = seqs[i]
        key = (s[:70], s[-70:], len(s) // 25)
        if key in seen: continue
        seen.add(key); out.append(i)
        if len(out) >= cap: break
    return out

g_no  = dedup(noSE, 250)
g_wi  = dedup(withSE, 220)
g_bg  = dedup(nocyc, 220)
print(f"after dedup/cap — noSE {len(g_no)}, withSE {len(g_wi)}, background {len(g_bg)}")

# JUD81's own U32 protein
jud = seq_from_fasta(open(f"{D}/in/jud81_query.faa").read()
                     .split(">OY782497.1_3633")[1].join([">OY782497.1_3633", ""])) \
      if False else None
jtxt = open(f"{D}/in/jud81_query.faa").read()
m = re.search(r">OY782497\.1_3633[^\n]*\n([A-Z\n\*]+?)(?=>|$)", jtxt)
jud = m.group(1).replace("\n", "").rstrip("*") if m else None
print("JUD81 U32:", len(jud) if jud else "NOT FOUND", "aa")

labels = {}
with open(f"{D}/out/phylo_input.faa", "w") as fh:
    for n, s in refs.items():
        fh.write(f">REF__{n}\n{s}\n"); labels[f"REF__{n}"] = "reference"
    if jud:
        fh.write(f">JUD81__U32_3633\n{jud}\n"); labels["JUD81__U32_3633"] = "jud81"
    for tag, group in (("NOSE", g_no), ("WITHSE", g_wi), ("BG", g_bg)):
        for i in group:
            nm = f"{tag}__{i.replace('|','_')}"
            fh.write(f">{nm}\n{seqs[i]}\n"); labels[nm] = tag
json.dump(labels, open(f"{D}/out/phylo_labels.json", "w"))
print(f"wrote {len(labels)} sequences -> {D}/out/phylo_input.faa")
