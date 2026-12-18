import glob, collections
rows, hdr = [], None
for f in sorted(glob.glob("{D}/out/screen_*.tsv")):
    for line in open(f):
        p = line.rstrip("\n").split("\t")
        if p[0] == "accession":
            hdr = p; continue
        rows.append(p)
ix = {h: i for i, h in enumerate(hdr)}
def num(r, k):
    try: return float(r[ix[k]])
    except Exception: return None
def has(r, k, t=30.0):
    v = num(r, k); return v is not None and v >= t

cyc = [r for r in rows if (num(r, "SQHop_cyclase_C") or 0) >= 100]
osc = [r for r in cyc if r[ix["DCTAE"]] == "True"]
noSE = [r for r in osc if not has(r, "SE")]
print(f"genomes={len(rows)}  cyclase={len(cyc)}  OSC(DCTAE)={len(osc)}  OSC-without-SE={len(noSE)}")

u32 = set(id(r) for r in noSE if has(r, "Peptidase_U32", 20.0))
fah = set(id(r) for r in noSE if has(r, "FA_hydroxylase"))
both = u32 & fah
print("\n--- the 240 OSC-without-SE genomes, partitioned ---")
print(f"  U32 only (no FA_hydroxylase) : {len(u32 - fah)}   <-- the conjecture's clean cases")
print(f"  FA_hydroxylase only (no U32) : {len(fah - u32)}   <-- AltSQE-type explains it")
print(f"  both U32 and FA_hydroxylase  : {len(both)}")
print(f"  neither                      : {len(noSE) - len(u32 | fah)}")

print("\n--- does U32 co-occur with the cyclase more than chance? ---")
withSE = [r for r in osc if has(r, "SE")]
u32_noSE = sum(1 for r in noSE if has(r, "Peptidase_U32", 20.0))
u32_withSE = sum(1 for r in withSE if has(r, "Peptidase_U32", 20.0))
print(f"  U32 present in {u32_noSE}/{len(noSE)} ({100*u32_noSE/max(len(noSE),1):.1f}%) of OSC genomes lacking SE")
print(f"  U32 present in {u32_withSE}/{len(withSE)} ({100*u32_withSE/max(len(withSE),1):.1f}%) of OSC genomes with SE")
noncyc = [r for r in rows if (num(r, "SQHop_cyclase_C") or 0) < 100]
u32_bg = sum(1 for r in noncyc if has(r, "Peptidase_U32", 20.0))
print(f"  U32 present in {u32_bg}/{len(noncyc)} ({100*u32_bg/max(len(noncyc),1):.1f}%) of genomes with no cyclase at all (background)")

print("\n--- assembly level of the clean U32-only set ---")
clean = [r for r in noSE if id(r) in (u32 - fah)]
print("  ", dict(collections.Counter(r[ix["level"]] for r in clean)))
print("   phylum:", dict(collections.Counter(r[ix["phylum"]] for r in clean)))
print("\n--- Spirochaetota OSCs specifically ---")
sp = [r for r in osc if r[ix["phylum"]] == "Spirochaetota"]
print(f"   {len(sp)} OSC-type cyclases; {sum(1 for r in sp if not has(r,'SE'))} lack SE")
print("\n--- cyclase length sanity (clean set) ---")
ls = sorted(int(r[ix["cyclase_len"]]) for r in clean if r[ix["cyclase_len"]].isdigit())
if ls: print(f"   n={len(ls)} min={ls[0]} median={ls[len(ls)//2]} max={ls[-1]}")
print("\n--- clean U32-only accessions (first 40) ---")
for r in clean[:40]:
    print(f"   {r[0]:18s} {r[ix['phylum']]:14s} {r[ix['level']]:16s} cyc={r[ix['SQHop_cyclase_C']]:>6s} u32len={r[ix['u32_len']]:>5s} {r[ix['organism']][:38]}")
