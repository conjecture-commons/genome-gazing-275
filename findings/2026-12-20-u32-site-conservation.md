---
id: 2026-12-20-u32-site-conservation
title: Two predicted iron–sulfur sites are conserved in U32 proteins from bacteria with and without a conventional epoxidase
status: proposed
date: 2026-12-20
authors:
  - name: Alex Bradley
    orcid: 0000-0002-4044-2802
    affiliation: Washington University in St. Louis
agents:
  - model: GPT-6
    harness: Codex
    role: Compared protein sequences, remeasured the archived model and prepared the analysis and report
builds_on:
  - 2026-12-20-reference-u32-association
  - 2026-12-18-u32-two-cluster-architecture
claims: [11]
data:
  - analyses/2026-12-20-reference-u32-association/calls.tsv
  - analyses/2026-12-20-reference-u32-association/panel.tsv
  - analyses/2026-12-20-reference-u32-association/references.sha256
  - analyses/2026-12-18-u32-two-cluster-architecture/u32_sf4_squalene.yaml
  - analyses/2026-12-20-u32-site-conservation/offsets.tsv
  - analyses/2026-12-20-u32-site-conservation/controls.tsv
  - analyses/2026-12-20-u32-site-conservation/backbones.tsv
  - https://doi.org/10.1093/nar/gki524
  - https://doi.org/10.1128/mBio.01319-19
  - https://doi.org/10.1073/pnas.2321242121
code: analyses/2026-12-20-u32-site-conservation/
---

## Result

The [genome comparison](2026-12-20-reference-u32-association.md) identified 45 close matches to a U32 protein associated with a candidate sterol cyclase. All 45 retain the eight residues that coordinate two iron–sulfur clusters in the [predicted structure](2026-12-18-u32-two-cluster-architecture.md), including all 12 from genomes with a conventional epoxidase hit.

## Method

We aligned the 45 distinct sequences with PyFAMSA 0.7.0 using two guide trees. We also checked the spacing of the second site's cysteines in four characterized U32 proteins from *Escherichia coli*. We measured distances to iron in one archived Boltz-2 model of the reference protein with two clusters and squalene. [Methods and replay](../analyses/2026-12-20-u32-site-conservation/METHODS.md)

## Evidence

**The same sites occur in both groups.** At reference positions 181, 185, 191 and 215, every sequence has cysteine, cysteine, histidine and cysteine, respectively. Positions 359, 364, 367 and 370 are all cysteines. Both alignments agree. The second site's exact cysteine spacing occurred in all 45 matches and none of the four controls. [Site calls](../analyses/2026-12-20-u32-site-conservation/sites.tsv) · [Residues by position](../analyses/2026-12-20-u32-site-conservation/positions.tsv)

**A possible oxygen donor.** In *E. coli*, the U32 proteins [UbiU and UbiV](https://doi.org/10.1128/mBio.01319-19) each bind an iron–sulfur cluster. [Isotope tracing](https://doi.org/10.1073/pnas.2321242121) implicates prephenate as the oxygen donor for anaerobic hydroxylation during ubiquinone synthesis. Chorismate mutase makes prephenate. A gene predicted to encode both a chorismate mutase domain and a domain of DAHP synthase, an enzyme earlier in that pathway, sits immediately beside U32 in 19/33 genomes without a conventional epoxidase hit and 8/12 with one. That association occurs in both groups. [Neighbor counts](../analyses/2026-12-20-reference-u32-association/summary.tsv)

**Where the substrate sits.** The sterol pathway requires an epoxide at an end of squalene. In the model, an internal double bond is closest to an iron of the first cluster. The nearest carbon of that bond lies 4.461 Å away. The two end double bonds lie 6.626 and 13.408 Å away by the same measure. [Bond distances](../analyses/2026-12-20-u32-site-conservation/alkenes.tsv) · [Metal contacts](../analyses/2026-12-20-u32-site-conservation/coordination.tsv)

![Distances from the six squalene double bonds to the closest iron at the first site](../analyses/2026-12-20-u32-site-conservation/distances.svg)

**Does the fold point to one reaction?** We used TM-align to compare the predicted bacterial protein with four AlphaFold DB models. Higher scores mean a closer structural match. On the same 425-residue scale, the score for UbiU (0.563) was close to those of two proteins involved in RNA modification, RlhA (0.559) and TrhP (0.557). UbiV scored 0.488. Reversing the input order, using the ligand-free model and filtering lower-confidence control residues left the same broad pattern. Overall shape alone cannot identify the substrate. [All comparisons](../analyses/2026-12-20-u32-site-conservation/folds.tsv) · [Control models](../analyses/2026-12-20-u32-site-conservation/controls.tsv)

## Limitations

These proteins were selected for sequence similarity. The conserved residues support a shared architecture. Cluster occupancy and substrate binding remain unmeasured. The prephenate precedent concerns hydroxylation of an aromatic ring. Forming an epoxide across a double bond requires different chemistry. Iron could transfer electrons without delivering oxygen directly, and a single predicted pose can neither establish nor exclude epoxidation.

## Next steps

The decisive evidence would be product identification tied to U32 activity. Formation of 2,3-oxidosqualene would support a direct role. Modification of a preformed sterol would favor a later step. Determining the oxygen source and the requirement for molecular oxygen would then establish the geochemical implications.
