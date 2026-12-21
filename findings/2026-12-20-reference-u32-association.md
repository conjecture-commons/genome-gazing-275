---
id: 2026-12-20-reference-u32-association
title: A specific U32 protein tracks the absence of a detectable squalene epoxidase in a bacterial genome panel
status: proposed
date: 2026-12-20
authors:
  - name: Alex Bradley
    orcid: 0000-0002-4044-2802
    affiliation: Washington University in St. Louis
agents:
  - model: GPT-6
    harness: Codex
    role: Predicted proteins from public genomes, checked sample provenance and gene order, and prepared the analysis and report
builds_on:
  - 2026-12-18-epoxidase-free-cyclase-screen
  - 2026-12-18-u32-polyphyletic
claims: [11]
data:
  - analyses/2026-12-20-reference-u32-association/panel.tsv
  - analyses/2026-12-20-reference-u32-association/relatives.tsv
  - analyses/2026-12-20-reference-u32-association/references.sha256
  - analyses/2026-12-20-reference-u32-association/origins.tsv
  - https://data.gtdb.ecogenomic.org/releases/release232/232.0/
  - https://www.ncbi.nlm.nih.gov/nuccore/OY782497.1
  - https://www.uniprot.org/uniprotkb/B7FXW1/entry
code: analyses/2026-12-20-reference-u32-association/
---

## Result

Sterol ring formation normally starts when a squalene epoxidase uses oxygen to supply the substrate for a cyclase. Among bacterial species with a candidate sterol cyclase, a close match to the U32-family protein next to the cyclase on chromosome OY782497.1 occurred in **33 of 36** representatives without a detectable conventional epoxidase and **12 of 189** with one.

![Frequency of the reference-like U32 and observed proximity to the cyclase](../analyses/2026-12-20-reference-u32-association/association.svg)

## Method

The [earlier survey](2026-12-18-u32-polyphyletic.md) pooled several U32 subfamilies. Here we selected one representative per species from the [genome screen](2026-12-18-epoxidase-free-cyclase-screen.md) using the Genome Taxonomy Database (GTDB) release 232 and at least 90% estimated completeness.

We called genes again with Pyrodigal 3.7.1. We searched all predicted proteins with PyHMMER 0.12.3 for a cyclase profile plus the DCTAE motif, the conventional epoxidase profile and a match to the reference U32 at 450 bits or more. This single-sequence search approximates the group in [conjecture 275](https://conjectures.claude.com/genome-gazing/275). The datasets overlap and the catalog used a different profile for GTDB. [Reproduction and cutoffs](../analyses/2026-12-20-reference-u32-association/METHODS.md)

## Evidence

**Specificity.** Removing the reference genus gave 32/35 versus 12/189. Scores of 350 or 500 bits gave the same counts as 450 in the full panel. A search for a close relative of the known alternative epoxidase from a diatom returned no qualifying match. [Summary](../analyses/2026-12-20-reference-u32-association/summary.tsv) · [Genome calls](../analyses/2026-12-20-reference-u32-association/calls.tsv)

**Gene order.** In 26 of the 33 candidates the reference-like U32 was within six gene positions of the highest-scoring cyclase. They were adjacent in 19. In the comparison group one of 12 showed that proximity. The remaining top hits lay on separate fragments. Four of the 12 comparison assemblies encoded both conventional enzyme profiles in separate regions of a single predicted protein. Gene fusions and assembly errors are both possible. [Coordinates and domains](../analyses/2026-12-20-reference-u32-association/context.tsv)

**Other cyclases.** Counting any qualifying cyclase raises the first count to 27/33 and leaves the comparison at 1/12. In GCA_964346625.1 a second qualifying cyclase lies two gene positions from U32. In GCA_003158455.1 a neighboring partial match carries DCTAE but falls below the score threshold. [All cyclase hits in the 45 assemblies](../analyses/2026-12-20-reference-u32-association/cyclases.tsv)

**Sample origins.** All 33 candidates came from mixed samples across 20 assembly projects. Nine species had another assembly from a different BioSample at the same completeness threshold. Eight had at least one such assembly with the linked pair and no conventional epoxidase hit. Some assemblies reuse reads. For example, GCA_036848375.1 and GCA_035404425.1 both trace to SRR5007228. [Candidates](../analyses/2026-12-20-reference-u32-association/carriers.tsv) · [Same-species comparison](../analyses/2026-12-20-reference-u32-association/same_species.tsv) · [Source records](../analyses/2026-12-20-reference-u32-association/origins.tsv)

## Limitations

Only two genera contained representatives in both epoxidase groups, and neither contained a qualifying U32 in this panel. Shared ancestry or ecology could explain some of the association. Assembly gaps, mixed bins and divergent enzymes complicate absence calls. These genomes provide no measurement of sterol production.

## Next steps

Identify a sterol attributable to a candidate bacterium. If the pathway is active, distinguish a role for U32 in making oxidosqualene from one in modifying an already cyclized product. Either role would require a separate test of oxygen dependence.
