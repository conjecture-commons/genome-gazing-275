---
id: 2026-12-21-epoxidase-cyclase-fusions
title: Bacterial epoxidase–cyclase fusions occur with and without a close U32 homolog
status: proposed
date: 2026-12-21
authors:
  - name: Alex Bradley
    orcid: 0000-0002-4044-2802
    affiliation: Washington University in St. Louis
agents:
  - model: GPT-6
    harness: Codex
    role: Checked predicted gene boundaries, mapped source reads and prepared the analysis and report
builds_on:
  - 2026-12-18-epoxidase-free-cyclase-screen
claims: [11]
data:
  - analyses/2026-12-21-epoxidase-cyclase-fusions/panel.tsv
  - analyses/2026-12-21-epoxidase-cyclase-fusions/dual.tsv
  - analyses/2026-12-21-epoxidase-cyclase-fusions/annotations.tsv
  - analyses/2026-12-21-epoxidase-cyclase-fusions/family_check.tsv
  - analyses/2026-12-21-epoxidase-cyclase-fusions/junction.tsv
  - analyses/2026-12-21-epoxidase-cyclase-fusions/quality.tsv
  - https://www.ncbi.nlm.nih.gov/sra/SRR5189948
code: analyses/2026-12-21-epoxidase-cyclase-fusions/
---

## Result

In the conventional sterol pathway, one enzyme adds oxygen to squalene and a second closes the rings. Some bacteria appear to encode both enzymes in one protein. Does this arrangement require the particular U32 protein proposed to help make sterols without molecular oxygen?

Among 189 bacterial species representatives with both enzyme signatures, the best cyclase carried an epoxidase domain in **4 of 12** with a close U32 match and **26 of 177** without one. In ten of those 26 we could detect no member of the broader U32 family. The fusion can therefore occur without a detectable U32.

## Method

We used a [fixed panel](https://github.com/conjecture-commons/genome-gazing-275/tree/6381d40502bb04c48470491a851505761cecf8bf/analyses/2026-12-20-reference-u32-association), searched the same predicted protein for both domains and checked the underlying DNA. We compared two gene-calling modes and public coding annotations. For one candidate lacking an annotation we also checked original DNA reads. The [methods and scripts](../analyses/2026-12-21-epoxidase-cyclase-fusions/METHODS.md) give thresholds and replay instructions.

## Evidence

- [Gene predictions](../analyses/2026-12-21-epoxidase-cyclase-fusions/dual.tsv) span both domains in all 30 cases. Public [annotations](../analyses/2026-12-21-epoxidase-cyclase-fusions/annotations.tsv) match 18 exactly and span two more with different starts. Ten had no available annotation file.
- For GCA_964478315.1, [source reads](../analyses/2026-12-21-epoxidase-cyclase-fusions/junction.tsv) support DNA continuity. One 302-base alignment crosses the entire estimated 204-base linker with six differences and no gap. At every position at least two distinct sequencing spots span the cut with 25 or more aligned bases on either side. At each of the 204 bases, at least five distinct spots [agree with the assembly at Q20 or better](../analyses/2026-12-21-epoxidase-cyclase-fusions/quality.tsv). One position also has a Q20 disagreement.
- Counting only cases where the strongest epoxidase and strongest cyclase coincide would miss three fusions in the group without a close U32 match. The [panel](../analyses/2026-12-21-epoxidase-cyclase-fusions/panel.tsv) records both definitions.

## Limitations

Related species share evolutionary history. The counts cannot establish enrichment independently of ancestry. In all four assemblies with a close U32 match, U32 and the fusion lie on different DNA fragments. Reads across one fusion cannot assign those fragments to the same cell. The data establish neither translation nor the activities of the two domains. U32 substrate and oxygen dependence remain open.

## Next steps

Check the other junctions in source libraries with adequate coverage and independently verify that the U32 and fusion genes belong to the same organism.
