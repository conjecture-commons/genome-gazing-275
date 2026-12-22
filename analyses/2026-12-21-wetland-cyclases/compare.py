from itertools import combinations

from check import ROOT, by, verify_table

W = F = ROOT / "trees"
from Bio import Phylo

trees = {p.stem: Phylo.read(p, "newick") for p in sorted(W.glob("*.treefile"))}
tips = {k: frozenset(n.name for n in t.get_terminals()) for k, t in trees.items()}


def splits(k, s):
    out = {}
    for n in trees[k].get_nonterminals():
        a = frozenset(v.name for v in n.get_terminals()) & s
        b = s - a
        if min(len(a), len(b)) < 2:
            continue
        if min(s) in a:
            a = b
        out[a] = max(out.get(a, 0), n.confidence or 0)
    return out


def conflict(a, b):
    return bool(a & b and a - b and b - a)


fus = set(by(F / "halves.tsv"))
dual = fus & tips["U32"]
rows = []
for i, j in combinations(trees, 2):
    for scope, s in [("all", tips[i] & tips[j]), ("fusion", tips[i] & tips[j] & fus)]:
        if len(s) < 4 or s == tips[i] & tips[j] and scope == "fusion":
            continue
        a = splits(i, s)
        b = splits(j, s)
        x = {k for k, v in a.items() if v >= 95}
        y = {k for k, v in b.items() if v >= 95}
        rows.append(
            {
                "first": i,
                "second": j,
                "scope": scope,
                "taxa": len(s),
                "shared": len(a.keys() & b.keys()),
                "possible": len(s) - 3,
                "strong1": len(x),
                "strong2": len(y),
                "both95": len(x & y),
                "conflict1": sum(any(conflict(u, v) for v in y) for u in x),
                "conflict2": sum(any(conflict(u, v) for u in x) for v in y),
            }
        )
verify_table(W / "splits.tsv", rows)
rows = []
for k, s in tips.items():
    for name, g in [("fusion", fus), ("dual", dual)]:
        target = s & g
        if len(target) < 2:
            continue
        sides = [
            (len(side), -v, side)
            for a, v in splits(k, s).items()
            for side in (a, s - a)
            if target <= side
        ]
        if sides:
            n, neg, side = min(sides)
            rows.append(
                {
                    "family": k,
                    "group": name,
                    "n": len(target),
                    "total": len(s),
                    "enclosing": n,
                    "support": -neg,
                    "extras": ",".join(sorted(side - target)),
                }
            )
verify_table(W / "groups.tsv", rows)
