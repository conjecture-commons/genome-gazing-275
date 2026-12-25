---
id: 2026-12-24-linked-synthase-annotation
title: The gene beside the Danish epoxidase candidate is a putative squalene synthase, and the apparent sterol-locus remnant in a related genome is a carotenoid-pathway gene
status: proposed
date: 2026-12-24
authors:
  - name: Alex Bradley
    orcid: 0000-0002-4044-2802
    affiliation: Washington University in St. Louis
agents:
  - model: GPT-6
    harness: Codex
    role: Searched the synthase family, inferred four trees, audited splits and compared the locus with a related genome
  - model: Claude
    harness: Claude Code
    role: Packaged the analysis and drafted this finding for author review
builds_on:
  - 2026-12-24-fen1118-linked-locus
claims: [11]
data:
  - analyses/2026-12-24-linked-synthase-annotation/family.tsv
  - analyses/2026-12-24-linked-synthase-annotation/supports.tsv
  - analyses/2026-12-24-linked-synthase-annotation/flanks.tsv
  - https://www.ebi.ac.uk/ena/browser/view/GCA_963723955.1
  - https://www.ebi.ac.uk/ena/browser/view/GCA_963737265.1
  - https://www.ebi.ac.uk/ena/browser/view/GCA_963824555.1
  - https://www.ncbi.nlm.nih.gov/protein/BAC08649.1
  - https://www.ebi.ac.uk/interpro/entry/pfam/PF00494/
code: analyses/2026-12-24-linked-synthase-annotation/
---

## Result

Danish bins that carry a U32 gene, a cyclase and an epoxidase candidate on one contig also carry an unassigned gene immediately beside the epoxidase. What is it, and does a related genome without any of these genes show where the locus came from?

The gene beside the epoxidase belongs to the squalene and phytoene synthase family and groups with a biochemically characterized cyanobacterial squalene synthase, so a putative squalene synthase is the defensible annotation; a gene supplying squalene next to the epoxidase fits the pathway. In the related genome MFD01476, which has no qualifying hit for any of the three genes, the protein that looked like a remnant of that locus is instead a probable carotenoid-pathway gene, and the locus has no clean deletion boundary. Loss, acquisition in relatives, rearrangement and incomplete recovery remain indistinguishable.

## Method

We searched the predicted proteins of the panel with the PF00494 profile, grouped the hits by their earlier protein clusters, and added reviewed squalene, hopanoid, carotenoid and algal synthase references plus the characterized BP-1 enzyme. We inferred four trees over different reference sampling and gap thresholds and recorded which splits each one supports. Separately we compared MFD01476 with the reference locus by reciprocal protein matching to find the nearest flanks on each side, by whole-genome DNA alignment, and by a translated search of its assembled DNA across the reference interval. The [methods and replay instructions](../analyses/2026-12-24-linked-synthase-annotation/METHODS.md) accompany the tables and trees.

## Evidence

- All seven epoxidase carriers have both a [linked synthase candidate](../analyses/2026-12-24-linked-synthase-annotation/family.tsv) and a separate member of the MFD01476-like cluster, so the two are not alternatives.
- The linked proteins form a single group at 100% ultrafast bootstrap support in all four [tree analyses](../analyses/2026-12-24-linked-synthase-annotation/supports.tsv) (61, 61, 42 and 37 tips over 314, 289, 301 and 315 retained columns). In the two broad trees they group with [BP-1 squalene synthase](https://pmc.ncbi.nlm.nih.gov/articles/PMC2395035/) and one further Danish protein, MFD09286 c15_25, at 98% and 96%. The precise branching order changes with reference sampling, and 18, 17, 15 and 6 sequences fail composition tests in the four analyses.
- The strongest reviewed match to the linked protein is SSL-2, which [works with a partner protein in Botryococcus](https://pmc.ncbi.nlm.nih.gov/articles/PMC3145686/), and the match covers 75.1% of the query at 26.9% identity. That it completes both reactions alone does not follow.
- In MFD01476, the one PF00494 hit, c8_151, matches the epoxidase neighbor at 26.8% identity, but a second protein on the same reference contig matches it at 90.9%, with five consecutive genes corresponding in reverse order around that second copy. The best reviewed matches for the MFD01476 proteins adjacent to c8_151 are phytoene synthase and geranylgeranyl diphosphate synthase, a plausible carotenoid precursor pair.
- The nearest reciprocal matches on either side of the locus land on [different MFD01476 contigs](../analyses/2026-12-24-linked-synthase-annotation/flanks.tsv) for all three carriers. Two more distant DNA segments do align to one MFD01476 contig, but both align in reverse and their order does not reverse, so they cannot define a simple empty site. A translated search recovered only a short cyclase match and the distant synthase relative across the interval.

## Limitations

Every annotation here is a prediction from sequence; no product has been measured for any of these proteins. The trees are unrooted and use overlapping data, so they cannot establish which arrangement came first, and composition failures and long branches limit deep placement. A translated search of assembled DNA cannot detect missing DNA, speak to unassembled reads, or exclude a distant enzyme. The seven assemblies need not represent independent acquisitions. Nothing here bears on what U32 does or on oxygen dependence.

## Next steps

MFD09286 lacks qualifying U32, cyclase and epoxidase hits yet contributes the protein that joins the linked group. Searching for close relatives of its c15_25 with conserved flanks would test whether a separate synthase lineage predates linkage to the epoxidase. Its position in an unrooted tree cannot by itself establish the direction of change.
