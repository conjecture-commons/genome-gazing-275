"""Neighbour-joining tree from a protein alignment, with Kimura's protein
distance correction and bootstrap support from column resampling."""
import os
import numpy as np, random, sys, collections
D = os.environ.get("CONJ_WORKDIR", ".")

names, seqs = [], []
cur = None
for line in open(f"{D}/phylo/phylo_trimmed.faa"):
    if line.startswith(">"):
        names.append(line[1:].strip()); seqs.append([])
    else:
        seqs[-1].append(line.strip())
seqs = [ "".join(s) for s in seqs ]
n, L = len(names), len(seqs[0])
print(f"{n} sequences x {L} columns")

A = np.frombuffer("".join(seqs).encode(), dtype=np.uint8).reshape(n, L)
GAP = ord("-")

def dist_matrix(cols=None):
    M = A if cols is None else A[:, cols]
    ok = M != GAP
    Dm = np.zeros((n, n))
    for i in range(n):
        both = ok[i] & ok              # (n, L)
        same = (M[i] == M) & both
        cnt = both.sum(1)
        diff = cnt - same.sum(1)
        p = np.where(cnt > 0, diff / np.maximum(cnt, 1), 0.75)
        p = np.clip(p, 0, 0.85)
        d = -np.log(np.maximum(1 - p - 0.2 * p * p, 1e-6))   # Kimura protein correction
        Dm[i] = d
    np.fill_diagonal(Dm, 0.0)
    return (Dm + Dm.T) / 2

def nj(Dm, labels):
    """Vectorised neighbour-joining; returns a Newick string."""
    d = Dm.copy().astype(float)
    nodes = list(labels)
    active = np.ones(len(nodes), dtype=bool)
    while active.sum() > 2:
        idx = np.where(active)[0]
        m = len(idx)
        sub = d[np.ix_(idx, idx)]
        r = sub.sum(1)
        Q = (m - 2) * sub - r[:, None] - r[None, :]
        np.fill_diagonal(Q, np.inf)
        a, b = np.unravel_index(np.argmin(Q), Q.shape)
        ia, ib = idx[a], idx[b]
        dab = sub[a, b]
        la = 0.5 * dab + (r[a] - r[b]) / (2 * (m - 2))
        lb = dab - la
        la, lb = max(la, 0.0), max(lb, 0.0)
        newlab = f"({nodes[ia]}:{la:.5f},{nodes[ib]}:{lb:.5f})"
        newd = 0.5 * (d[ia, idx] + d[ib, idx] - dab)
        d[ia, idx] = newd; d[idx, ia] = newd
        d[ia, ia] = 0.0
        nodes[ia] = newlab
        active[ib] = False
    i, j = np.where(active)[0]
    return f"({nodes[i]}:{max(d[i,j],0)/2:.5f},{nodes[j]}:{max(d[i,j],0)/2:.5f});"

print("distance matrix...", flush=True)
Dm = dist_matrix()
print("neighbour-joining...", flush=True)
tree = nj(Dm, names)
open(f"{D}/phylo/phylo.tree", "w").write(tree + "\n")
print("wrote phylo.tree")

# ---- bootstrap: split frequencies over resampled alignments ----
import dendropy
NREP = int(sys.argv[1]) if len(sys.argv) > 1 else 40
taxa = dendropy.TaxonNamespace(names)
main = dendropy.Tree.get(data=tree + "\n", schema="newick",
                         taxon_namespace=taxa, preserve_underscores=True)
main.encode_bipartitions()
counts = collections.Counter()
rng = random.Random(7)
for rep in range(NREP):
    cols = np.array([rng.randrange(L) for _ in range(L)])
    t = dendropy.Tree.get(data=nj(dist_matrix(cols), names) + "\n", schema="newick",
                          taxon_namespace=taxa, preserve_underscores=True)
    t.encode_bipartitions()
    for b in t.bipartition_encoding:
        counts[b.split_bitmask] += 1
    if (rep + 1) % 10 == 0: print(f"  bootstrap {rep+1}/{NREP}", flush=True)
for nd in main.preorder_node_iter():
    if nd.is_leaf() or nd.edge.bipartition is None: continue
    nd.label = str(round(100 * counts[nd.edge.bipartition.split_bitmask] / NREP))
main.write(path=f"{D}/phylo/phylo_boot.tree", schema="newick",
           suppress_rooting=True, unquoted_underscores=True)
print(f"wrote phylo_boot.tree with {NREP}-replicate support")
