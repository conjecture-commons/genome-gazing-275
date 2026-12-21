---
id: 2026-12-18-u32-two-cluster-architecture
title: A model of the U32 protein on GCA_963677705.1 places squalene near one of two predicted iron–sulfur sites
status: proposed
date: 2026-12-18
authors:
  - name: Alex Bradley
    orcid: 0000-0002-4044-2802
    affiliation: Washington University in St. Louis
agents:
  - model: Claude
    harness: Claude Code
    role: set up and ran the predictions, measured the coordination geometry, drafted this finding for author review
  - model: GPT-6
    harness: Codex
    role: Checked coding coordinates, model contacts and the limits of the family comparison
builds_on:
  - 2026-12-18-epoxidase-free-cyclase-screen
claims: [3]
data:
  - https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_963677705.1/ (source genome, contig OY782497.1)
  - https://www.ebi.ac.uk/interpro/entry/pfam/PF01136/ (Peptidase_U32)
  - https://www.ebi.ac.uk/interpro/entry/pfam/PF12392/ (DUF3656)
  - https://www.ebi.ac.uk/interpro/entry/pfam/PF16325/ (Peptidase_U32_C)
  - https://www.rcsb.org/structure/5D88 (experimental structure of Mk0906)
  - https://doi.org/10.1128/mBio.01319-19 (Pelosi et al. 2019, UbiU and UbiV iron-sulfur binding)
code: analyses/2026-12-18-u32-two-cluster-architecture/
---

## Result

Boltz-2 placed two supplied [4Fe–4S] clusters next to distinct sets of residues in the 425-residue U32 protein on GCA_963677705.1. The model also placed squalene in a channel near the first site. The U32 and cyclase genes are adjacent, with 29 intervening bases, but their predicted protein complex had low interface confidence.

## Method

We used the de novo gene calls on OY782497.1 from the earlier genome screen. The U32 coding interval spans bases 4,837,688–4,838,965 including the stop codon. The cyclase starts at 4,838,995. The [model input](../analyses/2026-12-18-u32-two-cluster-architecture/u32_sf4_squalene.yaml) contains the 425 translated residues. Domain boundaries came from PyHMMER searches against PF01136, PF12392 and PF16325.

Seven structures were predicted with Boltz-2, three diffusion samples each, multiple sequence alignments from the Boltz MSA server: the U32 protein alone; with one and with two [4Fe-4S] ligands (CCD code SF4); as a homodimer with two clusters; in complex with the cyclase; with two clusters plus squalene supplied as SMILES; and, as a positive control, the cyclase with 2,3-oxidosqualene. Predictions ran on one H100 in about ten minutes with `--no_kernels`, a speed option that does not affect the model.

We measured contacts in the top-ranked coordinate file (`model_0`) for each input. In the archived PDB files, the clusters have residue name LIG. The generic ligand report in `check_sites.py` gives the nearest atom of each protein residue to any cluster atom within 4.5 Å. These are minimum contacts with the whole cluster. The squalene report uses the same cutoff.

## Evidence

Confidence scores for `model_0` of each target were: cyclase with oxidosqualene 0.942 (ipTM 0.930), U32 alone 0.917 (pTM 0.937), U32 with one cluster 0.937 (ipTM 0.945), U32 with two clusters 0.935 (ipTM 0.956), U32 homodimer with two clusters 0.947 (ipTM 0.960), U32 with two clusters and squalene 0.934 (ipTM 0.957, interface pLDDT 0.860), and U32 with the cyclase 0.825 (pTM 0.729, ipTM 0.380).

Across the cluster-containing model_0 files, the closest contacts at the first site were His191 at 1.95 to 2.04 Å and Cys185, Cys215 and Cys181 at 2.25 to 2.47 Å. Cys211 was farther away at about 3.7 Å. At the second site Cys359, Cys364, Cys367 and Cys370 lay 2.20 to 2.52 Å from the cluster. The second site falls inside residues 190 to 425. This 236-residue segment had no detected match to the three profiles tested. The PF01136 match spanned positions 33 to 189 at 41.8 bits.

The model places all 30 squalene carbon atoms within 4.5 Å of protein atoms, with 27 contacting residues. The closest residues include Trp180 at 2.72 Å, Phe307 at 2.80 Å, Leu195 at 2.91 Å and Asn282 at 2.92 Å. Trp180 is adjacent in sequence to Cys181 of the first site.

Other members of the family have experimental data. [UbiU and UbiV](https://doi.org/10.1128/mBio.01319-19) each bind one iron–sulfur cluster and form a heterodimer. The crystal structure of [Mk0906](https://www.rcsb.org/structure/5D88) establishes a U32 fold. Neither result establishes the number of clusters or the reaction for this bacterial protein.

## Limitations

These are predictions with no experimental support. Structure predictors place ligands in plausible pockets whether or not the protein binds them, so neither cluster nor the squalene pose is evidence of binding. The cysteine agreement carries some weight only because the motifs were called from sequence beforehand, which makes the placement a consistency check rather than a discovery.

The model has lower confidence in the position of squalene than in the protein fold. Interface pLDDT falls to 0.860 for the best sample and 0.822 for others.

Predicted interface scores for small ligands and metal clusters are not calibrated the way they are for protein-protein interfaces, so ipTM values above should be read as internal comparisons, not probabilities.

The [family-wide tree](2026-12-18-u32-polyphyletic.md) sampled proteins from several lineages. A pose for one member cannot be generalized to the whole family.

We found no experimental structure or direct activity measurement for the specific U32 protein modeled here.

## Next steps

The first question is whether both predicted sites bind clusters in the protein. Iron and acid-labile sulfide measurements together with spectroscopy could test that prediction. Establishing which substrate the protein acts on would require a separate activity measurement.
