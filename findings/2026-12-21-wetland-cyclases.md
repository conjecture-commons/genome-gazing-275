---
id: 2026-12-21-wetland-cyclases
title: Wetland bacteria carry a U32 gene beside a cyclase missed by the DCTAE screen
status: proposed
date: 2026-12-21
authors:
  - name: Alex Bradley
    orcid: 0000-0002-4044-2802
    affiliation: Washington University in St. Louis
agents:
  - model: GPT-6
    harness: Codex
    role: Compared public genomes, inferred gene trees and audited sequence and neighborhood evidence
builds_on:
  - 2026-12-20-reference-u32-association
  - 2026-12-21-epoxidase-cyclase-fusions
claims: [11]
data:
  - analyses/2026-12-21-wetland-cyclases/samples.tsv
  - analyses/2026-12-21-wetland-cyclases/linkage.tsv
  - analyses/2026-12-21-wetland-cyclases/splits.tsv
  - analyses/2026-12-21-wetland-cyclases/trees/splits.tsv
  - https://www.ebi.ac.uk/ena/browser/view/ERR17627336
code: analyses/2026-12-21-wetland-cyclases/
---

## Result

The conventional route to sterols uses oxygen to make oxidosqualene. A cyclase then closes the rings. A particular U32 protein has been proposed to supply oxidosqualene when the conventional epoxidase is missing. The earlier search required the five amino acids DCTAE in the cyclase. What did that requirement miss?

Nine metagenome assemblies from Denmark and Sweden contain closely related cyclases with **DTTAE**. All nine carry a close match to the reference U32. In eight, the two genes are adjacent or separated by one gene. In the ninth they lie on separate fragments, with the cyclase one base from a fragment end. None had a qualifying conventional epoxidase hit.

## Method

We searched saved cyclase-family proteins and bacterial UniProt records without requiring a particular motif. We selected proteins with at least 60% sequence identity to one of three Danish candidates over at least 80% of both sequences. We repeated the gene searches in the nine assemblies and compared the cyclases with sterol, arborane and hopanoid enzymes. The [methods and replay instructions](../analyses/2026-12-21-wetland-cyclases/METHODS.md) accompany the alignments and trees.

## Evidence

- The [nine assemblies](../analyses/2026-12-21-wetland-cyclases/samples.tsv) represent six source samples. Four came from one Danish wetland soil sample. One Danish sediment protein and one Swedish peat protein have identical sequences.
- The eight distinct proteins grouped together with 100% ultrafast bootstrap support in the [110-sequence tree](../analyses/2026-12-21-wetland-cyclases/broad.treefile) and [59-sequence sensitivity analysis](../analyses/2026-12-21-wetland-cyclases/pass.treefile). Both excluded the catalytic region. Their placement favors an oxidosqualene cyclase assignment. [Bacterial oxidosqualene cyclases](https://pmc.ncbi.nlm.nih.gov/articles/PMC5240688/) can also produce nonsterol ring systems.
- None of the [nine U32 neighborhoods](../analyses/2026-12-21-wetland-cyclases/linkage.tsv) contained either of the two prephenate-associated domains tracked previously within six gene positions. Local clustering with those genes is therefore variable.
- The three complete Danish chromosomes each carry [neighboring matches](../analyses/2026-12-21-wetland-cyclases/markers.tsv) to respiratory oxidase subunits I, II and III and a heme biosynthesis enzyme. Oxygen utilization remains plausible.

## Limitations

The search reused selected hits. The three Danish queries are included in the counts. Shared ancestry limits independent replication. Both trees use overlapping data and the larger tree contains some repeated reference proteins. The observations cannot identify the lipid, show that U32 makes oxidosqualene or establish independence from molecular oxygen. No lipid measurement attributable to these organisms was identified.

## Next steps

Determine which substrate the cyclase accepts and identify its product. Evaluate the role of U32 and oxygen separately. Lipids measured in mixed wetland material would still require attribution to a producer.
