# The linked synthase candidate and the MFD01476 comparison

Run from this directory with Python 3.12 and the pins in [requirements.lock](requirements.lock). The stages reuse the panel, Swiss-Prot and IQ-TREE caches from the [linked-locus analysis](../2026-12-24-fen1118-linked-locus/METHODS.md) and the saved PF00494 profile and BP-1 sequence. Run `fen_gap.sh` first, then the Python scripts in order, then `mfd_reviewed.sh`.

```sh
bash fen_gap.sh
python mfd_coords.py     # coordinates
python mfd_blocks.py     # reciprocal matches
python mfd_family.py     # family search, reference set and three trees
python mfd_focus.py      # focused tree
python mfd_check.py      # split and flank checks
bash mfd_reviewed.sh
```

## The synthase family

[family.tsv](family.tsv), lines 2–47, is a PyHMMER search of the panel's predicted proteins with [PF00494.26](https://www.ebi.ac.uk/interpro/entry/pfam/PF00494/) from InterPro, reporting at E ≤0.001 and selecting at E ≤10⁻⁵. `linked` marks the proteins keyed as `neighbor325` in the linked-locus analysis, which sit immediately beside the epoxidase candidate. `MFDlike` marks membership in the prior protein cluster that contains MFD01476 c8_151. All seven epoxidase carriers have both a linked candidate and a separate MFDlike member, so the two groups are not alternatives. The [BP-1 reference](trees/BAC08649.faa) is NCBI BAC08649.1, a biochemically characterized squalene synthase now labeled *Thermosynechococcus vestitus*. Reviewed references cover squalene synthases, HpnC and HpnD, the algal SSL-1 and SSL-2, and the carotenoid CrtM and CrtB enzymes.

Alignments use PyFAMSA and trees use IQ-TREE 2.4.0, LG+G4, seed 275 and 1,000 ultrafast bootstraps, over candidates of at least 230 residues. `wide` and `strict` allow 50% and 20% gaps. `focus` subsamples the background sequences and adds CrtB references at 35% gaps. `simple` omits the Crt, SSL and other background hits at 50% gaps.

```sh
for a in wide strict focus simple
do
  iqtree2 -s "trees/$a.faa" -m LG+G4 -B 1000 -seed 275 -T 2 --prefix "$OUT/$a"
done
```

[supports.tsv](supports.tsv), lines 2–5, reports each split across the four trees: 61, 61, 42 and 37 tips over 314, 289, 301 and 315 retained columns. The linked group holds at 100% in all four. `absent` means the exact split was missing from that tree, and `NA` means a required tip was excluded, so the `linked_plus_BAC` column being absent in the two broad trees is consistent with MFD09286 c15_25 falling inside that group, where the combined split reaches 98% and 96%. Composition failures number 18, 17, 15 and 6. **These are sensitivity checks on overlapping data, and composition failures and long branches limit deep placement. The trees are unrooted and cannot establish which arrangement came first.**

Reviewed-protein matching used MMseqs2 at sensitivity 7.5 and E ≤10⁻⁵. The strongest reviewed match to the linked protein of GCA_963824555.1 is SSL-2, covering 75.1% of the query at 26.9% identity. SSL-2 works with a partner protein in *Botryococcus*, so a single protein completing both reactions does not follow. **All annotations here are predictions; no product has been measured.**

## The MFD01476 comparison

MFD01476 (GCA_963723955.1) and MFD09286 (GCA_963737265.1) are panel rows 20–21 and have no qualifying U32, cyclase or epoxidase hits. The reference interval runs from c0_318 through c0_325 of GCA_963824555.1.

Protein matching used MFD01476 as the query against each carrier. Its single PF00494 hit, c8_151, matches the GCA_963824555.1 epoxidase neighbor at 26.8% identity, while a second protein on the same reference contig, c0_99, matches it at 90.9%, with five consecutive genes corresponding in reverse order around that second copy. Both targets lie on CAWGPW010000001.1. The best reviewed matches for the MFD01476 proteins adjacent to c8_151 are P17056 and P54976, phytoene synthase and geranylgeranyl diphosphate synthase, a plausible carotenoid precursor pair. **Neither product has been measured.**

[flanks.tsv](flanks.tsv), lines 2–4, gives the nearest reciprocal protein match on each side of the locus, taking the highest bit score in each direction at E ≤10⁻⁵ with ≥70% coverage of both proteins each way. For all three carriers the two sides land on different MFD01476 contigs. DNA alignment with minimap2 2.31 `asm20`, keeping primary PAF columns 1–12 in zero-based half-open coordinates, places two more distant segments on one MFD01476 contig: query starts 295409 and 340885 against target starts 82540 and 120487, both on the minus strand. Because both align in reverse and their order does not reverse, **they cannot define a simple empty site.**

[translated.tsv](translated.tsv), lines 140 and 346, is a six-frame MMseqs2 search of assembled MFD01476 DNA at sensitivity 7.5, minimum ORF 25 amino acids and E ≤0.01. It recovered only a short cyclase match and the distant synthase relative across the reference interval, covering 14.1% and 68.8% of the respective queries. **This says nothing about unassembled reads and cannot distinguish loss, acquisition in relatives, rearrangement or incomplete recovery of this genome.**
