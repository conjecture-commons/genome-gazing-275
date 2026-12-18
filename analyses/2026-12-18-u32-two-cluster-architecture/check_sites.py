"""Which residues coordinate the predicted [4Fe-4S] clusters and the squalene?"""
import glob, math, os, collections

def parse(p):
    at = []
    for line in open(p):
        if line.startswith(("ATOM", "HETATM")):
            at.append(dict(
                rec=line[:6].strip(), name=line[12:16].strip(), resn=line[17:20].strip(),
                ch=line[21], resi=line[22:26].strip(),
                x=float(line[30:38]), y=float(line[38:46]), z=float(line[46:54])))
    return at

def near(at, sel, cutoff, only=None):
    out = collections.defaultdict(lambda: 9e9)
    for a in sel:
        for b in at:
            if b is a or b["resn"] in ("SF4", "HOH"):
                continue
            if only and b["name"] not in only:
                continue
            d = math.dist((a["x"], a["y"], a["z"]), (b["x"], b["y"], b["z"]))
            if d <= cutoff:
                k = f"{b['resn']}{b['resi']}({b['ch']})"
                out[k] = min(out[k], d)
    return dict(sorted(out.items(), key=lambda kv: kv[1]))

D = "out/fold"
for name in ("u32_sf4x2", "u32_sf4x1", "u32_dimer_sf4", "u32_sf4_squalene"):
    pdbs = sorted(glob.glob(f"{D}/{name}/**/*model_0.pdb", recursive=True))
    if not pdbs:
        print(f"\n### {name}: no model_0"); continue
    at = parse(pdbs[0])
    print(f"\n### {name}  ({os.path.basename(pdbs[0])}, {len(at)} atoms)")
    fes = [a for a in at if a["resn"] == "SF4" and a["name"].startswith("FE")]
    clusters = collections.defaultdict(list)
    for a in fes:
        clusters[(a["ch"], a["resi"])].append(a)
    for (ch, resi), grp in sorted(clusters.items()):
        cys = near(at, grp, 3.2, only={"SG"})
        print(f"  cluster SF4 {ch}{resi}: {len(grp)} Fe | Cys-SG within 3.2 A: "
              + (", ".join(f"{k} {v:.2f}" for k, v in cys.items() if k.startswith('CYS')) or "none"))
        other = {k: v for k, v in near(at, grp, 3.0).items() if not k.startswith('CYS')}
        if other:
            print(f"      other contacts <3.0 A: " + ", ".join(f"{k} {v:.2f}" for k, v in list(other.items())[:5]))
    lig = [a for a in at if a["rec"] == "HETATM" and a["resn"] not in ("SF4", "HOH")]
    if lig:
        byres = collections.defaultdict(list)
        for a in lig: byres[(a["resn"], a["ch"], a["resi"])].append(a)
        for (rn, ch, ri), grp in byres.items():
            env = near(at, grp, 4.5)
            env = {k: v for k, v in env.items() if not k.startswith(rn)}
            print(f"  ligand {rn} {ch}{ri} ({len(grp)} atoms): {len(env)} residues within 4.5 A")
            print(f"      closest: " + ", ".join(f"{k} {v:.2f}" for k, v in list(env.items())[:12]))
