---
id: 2026-12-18-u32-polyphyletic
title: U32 proteins sampled from genomes with a sterol-type cyclase and no detectable squalene epoxidase fall on multiple branches of the family tree
status: proposed
date: 2026-12-18
authors:
  - name: Alex Bradley
    orcid: 0000-0002-4044-2802
    affiliation: Washington University in St. Louis
agents:
  - model: Claude
    harness: Claude Code
    role: assembled the sequence set, built the tree, drafted this finding for author review
  - model: GPT-6
    harness: Codex
    role: Checked the reference translation and identified duplicate labels in the original tree input
builds_on:
  - 2026-12-18-epoxidase-free-cyclase-screen
claims: [2]
data:
  - https://www.uniprot.org/uniprotkb/P45527/ (UbiU, Escherichia coli)
  - https://www.uniprot.org/uniprotkb/P45475/ (UbiV, Escherichia coli)
  - https://www.uniprot.org/uniprotkb/P76403/ (TrhP, Escherichia coli)
  - https://www.uniprot.org/uniprotkb/P76104/ (RlhA, Escherichia coli)
  - https://rest.uniprot.org/unisave/R7JPV1 (PepU32#1 representative, deleted entry, archive version 1)
  - https://rest.uniprot.org/unisave/R6XKQ3 (PepU32#2 representative, deleted entry, archive version 1)
  - https://www.uniprot.org/uniprotkb/S1NZZ5/ (PepU32#3 representative)
  - https://www.uniprot.org/uniprotkb/H1YXA1/ (PepU32#4 representative)
  - https://www.uniprot.org/uniprotkb/H3NJ45/ (PepU32#5 representative)
  - https://rest.uniprot.org/unisave/D5MIQ1 (PepU32#6 representative, deleted entry, archive version 1)
  - https://www.uniprot.org/uniprotkb/P59916/ (PrtC, Porphyromonas gingivalis)
  - https://www.uniprot.org/uniprotkb/P56113/ (HP0169, Helicobacter pylori)
  - https://doi.org/10.1093/nar/gkx969 (Kimura et al. 2017, U32 subfamily classification)
  - https://doi.org/10.1128/mBio.01319-19 (Pelosi et al. 2019, subfamily representative sequences)
code: analyses/2026-12-18-u32-polyphyletic/
---

## Result

In a phylogeny of 573 U32-family entries including twelve published reference proteins, the U32 proteins from epoxidase-free sterol-cyclase genomes do not form a clade. Their most recent common ancestor subtends the entire tree, they occupy nine separate clades covering only 64 of 120 members, and their mean pairwise distance to each other exceeds their distance to U32 proteins from genomes that do have an epoxidase. A U32 protein is also present in 56.2% of genomes with no cyclase at all, so family-level presence carries little information.

## Method

Sequences were taken from the screen in the finding this builds on. Three groups were sampled after removing near-duplicates: 120 U32 proteins from sterol-cyclase genomes lacking an epoxidase, 220 from sterol-cyclase genomes with one, and 220 from genomes with no cyclase, together with the U32 protein from the complete carrier genome GCA_963677705.1. That reference was also present in the first group. Including the subfamily anchors, the tree has 573 tips representing 572 distinct amino acid sequences. The reported tree statistics retain the original labels. See the [reference check](../analyses/2026-12-18-u32-polyphyletic/reference_check.tsv), reproduced with `python3 reference_check.py phylo_input.faa reference_check.tsv` from the analysis directory.

Twelve reference proteins anchor the named subfamilies: the four characterized Escherichia coli paralogs UbiU, UbiV, TrhP and RlhA; the representatives used by Pelosi et al. 2019 for the six unnamed subfamilies of Kimura et al. 2017; and the two collagenase-annotated proteins PrtC from Porphyromonas gingivalis and HP0169 from Helicobacter pylori. Three of the subfamily representatives are deleted TrEMBL entries and were retrieved from the UniProt unisave archive at version 1.

The 573 sequences were aligned with pyfamsa 0.7.0 (FAMSA, UPGMA guide tree), giving 2,888 columns, trimmed to the 816 columns present in at least 35% of sequences. Pairwise distances used Kimura's protein correction, d = -ln(1 - p - 0.2p²), on the trimmed alignment with pairwise gap deletion. The tree is neighbour-joining, with support from 40 bootstrap replicates of column resampling. Clade and distance statistics were computed with dendropy 5.1.3 on the midpoint-rooted tree.

## Evidence

The most recent common ancestor of the 120 epoxidase-free U32 proteins subtends all 573 tips, so they are polyphyletic on this tree. They form nine clades of three or more tips containing only epoxidase-free members, together covering 64 of 120; the remaining 56 sit singly among other groups.

Nearest named subfamily by patristic distance is spread across five references for the epoxidase-free group: PepU32#5 38%, RlhA 24%, PepU32#1 22%, PepU32#4 10%, UbiU 3%. The group from epoxidase-bearing genomes is concentrated, with 83% nearest PepU32#4.

Mean patristic distances are 3.211 within the epoxidase-free group, 1.549 within the epoxidase-bearing group, 1.888 within the background group, 2.807 between epoxidase-free and epoxidase-bearing, and 3.139 between epoxidase-free and background. The epoxidase-free proteins are therefore more distant from each other than from the comparison groups.

A U32 protein occurs in 165 of 211 length-filtered sterol-cyclase genomes lacking an epoxidase (78.2%), in 448 of 970 with one (46.2%), and in 13,013 of 23,141 genomes with no cyclase at all (56.2%).

The U32 protein on GCA_963677705.1 is an outlier even within this set: its nearest reference, PepU32#5, sits at a patristic distance of 4.217, beyond any within-group mean. It is 425 aa with a PF01136 match of only 41.8 bits spanning residues 33 to 189, no DUF3656 and no Peptidase_U32_C domain.

## Limitations

This is a distance-based neighbour-joining tree, not maximum likelihood, and 40 bootstrap replicates is a modest number. A likelihood tree with a fitted substitution model would be the appropriate confirmation. Polyphyly this extensive is unlikely to reverse, but subfamily assignments of individual sequences may.

The screen detected U32 proteins with family-level profile PF01136 at ≥20 bits, whereas the catalog analysis used a clade-specific profile at ≥500 bits. These are different operations. This finding does not reproduce the catalog's clade definition; it tests whether the proteins recovered by a family-level search in the relevant genomes form a clade, and they do not. If the catalog's bespoke profile defines a genuine monophyletic group, publishing that profile or its seed alignment would allow a direct test.

An earlier pass in this work assigned the epoxidase-bearing proteins to RlhA by profile bit-score best-hit. The tree places them in PepU32#4. Bit-score best-hits are biased by length and accessory domains, RlhA being 653 aa including DUF3656, most of which the alignment trimming removed. The tree result is reported here and supersedes the earlier one.

Sampling caps and near-duplicate removal mean the groups are samples, not censuses.

## Next steps

A maximum-likelihood tree with branch support would most change confidence. Beyond that, the clade claim can only be tested directly against the catalog's own profile, which is not public.
