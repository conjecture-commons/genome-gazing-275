---
id: 2026-12-18-u32-two-cluster-architecture
title: Structure prediction places two iron-sulfur sites on the U32 protein of GCA_963677705.1, the second in a region with no recognised domain, and admits squalene to a channel ending at the first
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
builds_on:
  - 2026-12-18-epoxidase-free-cyclase-screen
claims: [3]
data:
  - https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_963677705.1/ (source genome, contig OY782497.1)
  - https://www.ebi.ac.uk/interpro/entry/pfam/PF01136/ (Peptidase_U32)
  - https://www.ebi.ac.uk/interpro/entry/pfam/PF12392/ (DUF3656)
  - https://www.ebi.ac.uk/interpro/entry/pfam/PF16325/ (Peptidase_U32_C)
  - https://www.rcsb.org/structure/5D88 (Mk0906, the only experimental U32 structure)
  - https://doi.org/10.1128/mBio.01319-19 (Pelosi et al. 2019, UbiU and UbiV iron-sulfur binding)
code: analyses/2026-12-18-u32-two-cluster-architecture/
---

## Result

In Boltz-2 predictions, the 426-residue U32 protein encoded next to the sterol cyclase on GCA_963677705.1 binds two separate [4Fe-4S] clusters. The first uses His191 together with Cys181, Cys185 and Cys215; the second uses Cys359, Cys364, Cys367 and Cys370, inside a 237-residue C-terminal region that matches no Pfam domain. Both cysteine sets were identified from sequence before any structure was computed. The protein also predicts a confident homodimer and admits squalene into a hydrophobic channel that terminates at the first cluster, but forms no confident interface with the cyclase despite the two genes lying 30 bp apart.

## Method

Sequences were taken from the de novo gene calls on contig OY782497.1 described in the finding this builds on. Domain boundaries came from pyhmmer searches against PF01136, PF12392 and PF16325.

Seven structures were predicted with Boltz-2, three diffusion samples each, multiple sequence alignments from the Boltz MSA server: the U32 protein alone; with one and with two [4Fe-4S] ligands (CCD code SF4); as a homodimer with two clusters; in complex with the cyclase; with two clusters plus squalene supplied as SMILES; and, as a positive control, the cyclase with 2,3-oxidosqualene. Predictions ran on one H100 in about ten minutes with `--no_kernels`, a speed option that does not affect the model.

Coordination geometry was measured directly from the `model_0` coordinates: all protein atoms within 3.2 Å of any cluster iron for the metal sites, and all residues within 4.5 Å for the squalene pose. The script is in the analyses folder.

## Evidence

Confidence scores for `model_0` of each target were: cyclase with oxidosqualene 0.942 (ipTM 0.930), U32 alone 0.917 (pTM 0.937), U32 with one cluster 0.937 (ipTM 0.945), U32 with two clusters 0.935 (ipTM 0.956), U32 homodimer with two clusters 0.947 (ipTM 0.960), U32 with two clusters and squalene 0.934 (ipTM 0.957, interface pLDDT 0.860), and U32 with the cyclase 0.825 (pTM 0.729, ipTM 0.380).

At the first site, the closest contacts are His191 at 1.96 to 2.04 Å and Cys185, Cys215 and Cys181 at 2.25 to 2.47 Å across replicates, with Cys211 further out near 3.7 Å. At the second site, Cys359, Cys364, Cys367 and Cys370 all sit between 2.20 and 2.52 Å. The second site falls inside residues 190 to 426, a region returning no match to PF01136, PF12392 or PF16325; the U32 domain itself spans only residues 33 to 189 at 41.8 bits.

The squalene pose places 30 ligand atoms within 4.5 Å of 27 residues, the nearest being Trp180 at 2.72 Å, Phe307 at 2.80 Å, Leu195 at 2.91 Å, Phe324 at 3.20 Å, Val213 at 3.33 Å and Tyr283 at 3.41 Å. Trp180 is adjacent in sequence to Cys181 of the first cluster.

Two clusters is what has been proposed for the two-electron chemistry attributed to this family, achieved elsewhere either by heterodimerisation, as for UbiU with UbiV, or by appending a cysteine-rich accessory domain, as for RlhA with DUF3656. This protein has neither a partner gene in its operon nor a recognised accessory domain. Histidine coordination has precedent in the family: the only experimental U32 structure, Mk0906, binds a zinc ion through histidine and cysteine side chains.

## Limitations

These are predictions with no experimental support. Structure predictors place ligands in plausible pockets whether or not the protein binds them, so neither cluster nor the squalene pose is evidence of binding. The cysteine agreement carries some weight only because the motifs were called from sequence beforehand, which makes the placement a consistency check rather than a discovery.

The squalene pose is the weakest part: interface pLDDT falls to 0.860 for the best sample and 0.822 for others, well below the protein's own confidence.

Predicted interface scores for small ligands and metal clusters are not calibrated the way they are for protein-protein interfaces, so ipTM values above should be read as internal comparisons, not probabilities.

A single protein is not a family. A separate finding reports that the U32 proteins in these genomes are polyphyletic, so nothing here generalises beyond this sequence.

No experimental structure, spectroscopy or activity measurement exists for any protein in this family. No U32 protein in any organism has been shown to turn over a substrate in vitro.

## Next steps

Iron and acid-labile sulfide quantitation on recombinant protein, with EPR after reduction, would establish whether two clusters are present at all. Cysteine-to-alanine substitution at the predicted second site, with loss of cluster content, would test whether the unannotated region supplies it. Either is a prerequisite for taking the catalytic proposal seriously.
