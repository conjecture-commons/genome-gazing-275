---
id: 2026-12-24-u32-epoxidase-fragment-sharing
title: In the twelve panel genomes carrying both a close U32 and a conventional epoxidase candidate, the two genes never share an assembled fragment
status: proposed
date: 2026-12-24
authors:
  - name: Alex Bradley
    orcid: 0000-0002-4044-2802
    affiliation: Washington University in St. Louis
agents:
  - model: GPT-6
    harness: Codex
    role: Re-called genes per assembly, audited fragment membership and mapped source reads across the proposed join
  - model: Claude
    harness: Claude Code
    role: Packaged the analysis and drafted this finding for author review
builds_on:
  - 2026-12-20-reference-u32-association
  - 2026-12-21-epoxidase-cyclase-fusions
claims: [11]
data:
  - analyses/2026-12-24-u32-epoxidase-fragment-sharing/linkage.tsv
  - analyses/2026-12-24-u32-epoxidase-fragment-sharing/hits.tsv
  - https://www.ebi.ac.uk/ena/browser/view/SRR8465028
  - https://www.ebi.ac.uk/ena/browser/view/SRR8464962
  - https://www.ebi.ac.uk/ena/browser/view/GCA_964491625.1
  - https://www.ebi.ac.uk/ena/browser/view/GCA_964616265.1
code: analyses/2026-12-24-u32-epoxidase-fragment-sharing/
---

## Result

An earlier comparison of 225 species representatives found twelve that carry both a close match to the reference U32 and a hit to the conventional squalene epoxidase profile. If those twelve are real counterexamples to replacement, the two genes should sometimes sit on the same piece of DNA.

They never do. In all twelve, the epoxidase hit lies on a different assembled fragment from the U32. In one genome the cyclase shares the U32 fragment, overlapping the U32 by four bases on the same strand, and in seven the epoxidase shares a fragment with a cyclase, but no genome places the U32 and a qualifying epoxidase together, and none places all three on one fragment. All twelve are Myxococcota reconstructed from mixed samples, so coexistence in one organism is neither shown nor excluded.

## Method

We took the twelve panel genomes with an epoxidase call and a U32 score of at least 450 bits, verified the stored proteome hashes, and re-called and re-scored every predicted protein per assembly with the original profiles and thresholds. For each genome we recorded which assembled fragment carried each call. For the one genome whose U32 and cyclase are adjacent, we mapped the two source read libraries against the bin to compare the depth of the U32–cyclase and epoxidase fragments with the rest of the bin, and we searched both libraries for read pairs spanning a proposed junction between them in a related bin from the same samples. The [methods and replay instructions](../analyses/2026-12-24-u32-epoxidase-fragment-sharing/METHODS.md) accompany the tables.

## Evidence

- The [fragment audit](../analyses/2026-12-24-u32-epoxidase-fragment-sharing/linkage.tsv) gives, across the twelve genomes, sums of 0 for an epoxidase on the U32 fragment, 1 for a cyclase on the U32 fragment, 7 for an epoxidase sharing a fragment with a cyclase, and 0 for all three together. Four genomes have all four indicators at zero. Fragment identity alone does not imply proximity.
- The single U32–cyclase pair is in GCA_964491625.1, where the two genes overlap by four bases on the same strand. Its epoxidase candidate is on a separate fragment.
- In that bin the U32–cyclase and epoxidase fragments track the rest of the bin in both libraries: 9.76x and 10.14x against a background median of 9.67x in SRR8465028, and 0.97x and 0.94x against 0.94x in SRR8464962. An obvious coverage mismatch is therefore unlikely, though organisms that vary together would also be binned together.
- In the related bin GCA_964616265.1, one pair (SRR8465028.587524) maps to the two fragment ends in compatible orientations, with ends overlapping by 42 bases and one disagreement; a separate read (SRR8465028.1347463, mate 2) matches the proposed join exactly but extends only 14 bases past the overlap on its shorter side, and the disputed base has a quality score of 11 in that read. No single read contains both exact 25-base flanks, and several other reads differ at multiple positions. The join remains provisional and neither assembly was changed.

## Limitations

Fragmentation can separate genes that belong to the same organism, and binning can group genes from different organisms, so an absence of shared fragments is not an absence of coexistence. The rescan uses the original profile thresholds and therefore misses divergent sequences, including the DTTAE cyclases reported separately. The two read libraries come from the same two Carex rhizosphere samples and are not independent field observations. Nothing here shows that either protein is active, identifies a product, or bears on oxygen dependence. These twelve genomes are a separate set from the Danish bins where all three genes do share a contig.

## Next steps

Independent long molecules spanning the proposed junction and extending into unique sequence on each side would settle whether that bin's U32 and epoxidase occupy one genome. For the broader question, an identified product attributable to a named organism matters more than further assembly argument.
