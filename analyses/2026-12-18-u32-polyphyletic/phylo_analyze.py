"""Where do the epoxidase-less U32 proteins sit relative to the named subfamilies?"""
import os
import json, collections
import dendropy

D = os.environ.get("CONJ_SCRATCH", ".")
labels = json.load(open(f"{D}/out/phylo_labels.json"))
t = dendropy.Tree.get(path=f"{D}/out/phylo.tree", schema="newick",
                      preserve_underscores=True)
t.is_rooted = False
taxa = [n.taxon.label for n in t.leaf_node_iter()]
print(f"tips: {len(taxa)}")
grp = collections.Counter(labels.get(x, "?") for x in taxa)
print("by group:", dict(grp))

# midpoint-root so clade statements are stable
t.reroot_at_midpoint(update_bipartitions=True)

# 1. nearest reference for every query, by patristic distance
pdm = t.phylogenetic_distance_matrix()
tx = {n.taxon.label: n.taxon for n in t.leaf_node_iter()}
refs = [x for x in taxa if x.startswith("REF__")]
assign = collections.defaultdict(collections.Counter)
jud_near = None
for x in taxa:
    if x.startswith("REF__"): continue
    best, bd = None, float("inf")
    for r in refs:
        d = pdm.distance(tx[x], tx[r])
        if d < bd: bd, best = d, r
    g = labels.get(x, "?")
    assign[g][best.replace("REF__", "")] += 1
    if x.startswith("JUD81"): jud_near = (best.replace("REF__", ""), bd)

print("\n--- nearest named subfamily in the tree ---")
for g in ("NOSE", "WITHSE", "BG"):
    tot = sum(assign[g].values())
    if not tot: continue
    top = ", ".join(f"{k} {v} ({100*v/tot:.0f}%)" for k, v in assign[g].most_common(5))
    print(f"  {g:7s} n={tot:4d}  {top}")
if jud_near:
    print(f"\n  JUD81 U32 nearest reference: {jud_near[0]} at patristic distance {jud_near[1]:.3f}")
    print(f"  (median query-to-nearest-ref distance for context below)")

# 2. is the no-epoxidase set monophyletic?
nose = set(x for x in taxa if labels.get(x) == "NOSE")
print(f"\n--- monophyly of the {len(nose)} epoxidase-less U32 proteins ---")
mrca = t.mrca(taxon_labels=list(nose))
under = set(n.taxon.label for n in mrca.leaf_iter())
foreign = under - nose
print(f"  their MRCA subtends {len(under)} tips, of which {len(foreign)} are NOT epoxidase-less")
print(f"  monophyletic: {len(foreign) == 0}")
if foreign:
    fg = collections.Counter(labels.get(x, "?") for x in foreign)
    print(f"  intruders by group: {dict(fg)}")
    frac = len(nose) / len(under)
    print(f"  the group makes up {100*frac:.1f}% of its own smallest enclosing clade")

# 3. how many distinct clades do they occupy?
def clades_of(group, min_size=3):
    members = set(x for x in taxa if labels.get(x) == group)
    found = []
    for node in t.postorder_node_iter():
        if node.is_leaf(): continue
        tips = set(n.taxon.label for n in node.leaf_iter())
        if len(tips) < min_size: continue
        if tips <= members:
            if not any(tips <= s for s in found): found.append(tips)
    maximal = [s for s in found if not any(s < o for o in found)]
    return maximal

for g in ("NOSE", "WITHSE"):
    cl = clades_of(g)
    covered = sum(len(c) for c in cl)
    n = sum(1 for x in taxa if labels.get(x) == g)
    print(f"\n  {g}: {len(cl)} pure clades of >=3 tips, covering {covered}/{n} members"
          f" (largest {max((len(c) for c in cl), default=0)})")

# 4. mean patristic distance within and between
import statistics, random
random.seed(3)
def sample_pairs(a, b, k=4000):
    a, b = list(a), list(b)
    out = []
    for _ in range(k):
        x, y = random.choice(a), random.choice(b)
        if x != y: out.append(pdm.distance(tx[x], tx[y]))
    return out
A = [x for x in taxa if labels.get(x) == "NOSE"]
B = [x for x in taxa if labels.get(x) == "WITHSE"]
C = [x for x in taxa if labels.get(x) == "BG"]
print("\n--- mean patristic distance (tree-based, replaces the earlier identity metric) ---")
for nm, pr in (("within no-epoxidase", (A, A)), ("within with-epoxidase", (B, B)),
               ("within background", (C, C)), ("no-epox vs with-epox", (A, B)),
               ("no-epox vs background", (A, C))):
    v = sample_pairs(*pr)
    print(f"  {nm:24s} {statistics.mean(v):.3f}")
