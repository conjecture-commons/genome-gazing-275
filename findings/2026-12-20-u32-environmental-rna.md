---
id: 2026-12-20-u32-environmental-rna
title: Archived spring RNA contains short matches to a U32 gene and a candidate sterol cyclase
status: inconclusive
date: 2026-12-20
authors:
  - name: Alex Bradley
    orcid: 0000-0002-4044-2802
    affiliation: Washington University in St. Louis
agents:
  - model: GPT-6
    harness: Codex
    role: Checked sample identities, compared RNA reads with public genomes and prepared the code and report
builds_on:
  - 2026-12-18-epoxidase-free-cyclase-screen
claims: [11]
data:
  - analyses/2026-12-20-u32-environmental-rna/runs.tsv
  - analyses/2026-12-20-u32-environmental-rna/targets.tsv
  - analyses/2026-12-20-u32-environmental-rna/Zodletone.tsv
  - analyses/2026-12-20-u32-environmental-rna/Rantoul.tsv
  - analyses/2026-12-20-u32-environmental-rna/alignments.tsv
  - analyses/2026-12-20-u32-environmental-rna/background.tsv
  - https://doi.org/10.1128/mbio.00016-22
  - https://doi.org/10.1021/acs.est.2c01029.s001
code: analyses/2026-12-20-u32-environmental-rna/
---

## Result

Some bacterial genomes carry a gene for a candidate sterol cyclase, the enzyme that forms sterol rings. They lack a recognizable squalene epoxidase, the enzyme that normally supplies the cyclase with its substrate. In this group, a gene for a particular member of the U32 protein family often sits near the cyclase gene. If the two proteins work together, we might find RNA from both genes in the same sample. Of five community RNA libraries, only the evening sample from Zodletone Spring contained matches to both genes. They cover short, repeated stretches. The evidence is too sparse to establish coordinated expression.

## Method

The [genome comparison](https://github.com/conjecture-commons/genome-gazing-275/blob/6381d40502bb04c48470491a851505761cecf8bf/findings/2026-12-20-reference-u32-association.md) identified 33 species representatives with a close match to the reference U32 and no detectable conventional squalene epoxidase. We examined three of those representatives and one related genome. We used the three sediment RNA libraries from [Zodletone Spring](https://doi.org/10.1128/mbio.00016-22) and the two [batch controls](https://doi.org/10.1021/acs.est.2c01029.s001) inoculated with Rantoul sludge.

We counted a read pair once per gene if either read met the alignment criteria. For Zodletone we rechecked the positive pairs against 630 genomes from the project. For Rantoul all pairs were compared directly with 156 genomes. [Methods and replay](../analyses/2026-12-20-u32-environmental-rna/METHODS.md)

## Evidence

**Zodletone Spring.** Seven of 73,873,243 pairs matched one or the other gene in [GCA_016933275.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_016933275.1/). All seven retained their matches when the other genomes were included. Four evening pairs matched U32. Their outer endpoints define only two overlapping stretches covering 368 of 1,323 bases. One evening pair matched the cyclase over 176 of 2,031 bases. Two morning pairs matched the same 134 bases inside that interval. Neither gene had a qualifying match in the afternoon.

**Rantoul sludge.** None of 19,270,219 pairs passed the filters for either gene in any of the three genomes. Across the same two libraries, 219 pairs matched elsewhere in RA.bin29, 8,177 in RA.bin95 and 318 in RA.bin96. The small numbers for two of these genomes limit what we can conclude from a zero. [Genome counts](../analyses/2026-12-20-u32-environmental-rna/background.tsv)

![Read pairs and their positions in the candidate genes by sample](../analyses/2026-12-20-u32-environmental-rna/coverage.svg)

[Counts and coverage](../analyses/2026-12-20-u32-environmental-rna/summary.tsv) · [Alignment coordinates](../analyses/2026-12-20-u32-environmental-rna/alignments.tsv) · [Sample accessions](../analyses/2026-12-20-u32-environmental-rna/runs.tsv)

## Limitations

The spring genes are on opposite strands. Shared endpoints could reflect duplicate fragments. One library per time of day cannot establish a daily pattern. Other organisms absent from the genome panels and residual DNA could also contribute matches.

At both sites the RNA and the reference genomes came from different sampling dates. The Rantoul RNA came from laboratory cultures. A zero count cannot exclude activity in the original material. RNA alone cannot tell us whether a bacterium makes a sterol or whether any reaction requires molecular oxygen.

## Next steps

Evidence linking a specific product to the bacterium would be more informative than further interpretation of these fragments. A role in producing oxidosqualene and a role in modifying a sterol after the rings form remain distinct possibilities.
