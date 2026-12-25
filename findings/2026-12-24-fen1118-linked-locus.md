---
id: 2026-12-24-fen1118-linked-locus
title: Three Danish metagenome bins carry the U32 gene, a cyclase and a conventional squalene epoxidase candidate together on one continuous contig
status: proposed
date: 2026-12-24
authors:
  - name: Alex Bradley
    orcid: 0000-0002-4044-2802
    affiliation: Washington University in St. Louis
agents:
  - model: GPT-6
    harness: Codex
    role: Assembled the family panel, called genes, inferred the gene and background trees and audited the splits
  - model: Claude
    harness: Claude Code
    role: Packaged the analysis and drafted this finding for author review
builds_on:
  - 2026-12-20-reference-u32-association
  - 2026-12-21-wetland-cyclases
claims: [11]
data:
  - analyses/2026-12-24-fen1118-linked-locus/panel.tsv
  - analyses/2026-12-24-fen1118-linked-locus/splits.tsv
  - analyses/2026-12-24-fen1118-linked-locus/sites.tsv
  - https://www.ebi.ac.uk/ena/browser/view/GCA_963782545.1
  - https://www.ebi.ac.uk/ena/browser/view/GCA_963796685.1
  - https://www.ebi.ac.uk/ena/browser/view/GCA_963824555.1
  - https://data.gtdb.ecogenomic.org/releases/release232/232.0/bac120_taxonomy_r232.tsv.gz
code: analyses/2026-12-24-fen1118-linked-locus/
---

## Result

The conjecture rests on an absence. A particular U32 protein is proposed to supply oxidosqualene in bacteria whose genomes encode a sterol cyclase but no recognizable squalene epoxidase, and the U32 gene usually sits within a few genes of the cyclase. If the U32 protein replaces the epoxidase, the two should rarely be found in the same organism.

Three metagenome bins from two Danish soil samples carry all three genes on one continuous stretch of assembled DNA. The U32, cyclase and epoxidase candidates lie within intervals of 8,231, 8,022 and 8,267 bases with no ambiguous bases, all on the same strand, with other genes between the cyclase and the epoxidase. A close U32 is therefore compatible with a conventional epoxidase candidate in the same pathway region, and proximity to a cyclase is on its own a weak argument for replacement.

## Method

We built a GTDB r232 family panel around the reference lineage and called genes in each assembly with the reference screen's caller, then searched for the three gene families with the same thresholds used in the original screen. For the assemblies carrying all three we measured the span, strand and ambiguous-base content of the interval and its distance to the nearest contig end, and we re-called genes in metagenome mode as a check. We then inferred gene trees for the U32, cyclase and epoxidase families and a concatenated single-copy background tree for the same genomes, and audited which splits each tree supports. The [methods and replay instructions](../analyses/2026-12-24-fen1118-linked-locus/METHODS.md) accompany the tables and trees.

## Evidence

- The [panel](../analyses/2026-12-24-fen1118-linked-locus/panel.tsv) contains 16 Fen-1118 assemblies, 11 Fen-1137 species representatives and four FEN-1088 assemblies. Three bins carry all three candidates on one interval: MFD02416.bin.1.176 (GCA_963782545.1), MFD05502.bin.2.118 (GCA_963796685.1) and MFD05502.bin.2.3 (GCA_963824555.1). These are two sample sources, not three. None of the three accessions appears in the earlier 26,092-genome screen.
- The loci lie well inside their contigs, 422,853, 297,791 and 16,609 bases from the nearest end. Re-calling in metagenome mode confirmed all nine predictions, with a 36-base cyclase start difference in GCA_963824555.1.
- Two epoxidase predictions are 452 amino acids. The third, in GCA_963796685.1, is 260 amino acids: a full-length query from GCA_963782545.1 aligns to that contig at query positions 1–181 and 169–451 in different reading frames. Assembly error and genuine disruption are both consistent with this.
- In the [split audit](../analyses/2026-12-24-fen1118-linked-locus/splits.tsv) the three Danish bins plus one US bin group at 97% in the matched U32 tree, 99% in the matched cyclase tree and 100% in the matched background tree. Across the wider set of six epoxidase carriers the U32 and cyclase splits reach only 81% and 59% while an incompatible background split reaches 95%; excluding two genomes flagged for unusual amino acid composition gives 96%, 79% and 99%. Shared inheritance is plausible for the Danish group; the wider pattern is not resolved.
- In Swedish and Russian relatives a [different gene](../analyses/2026-12-24-fen1118-linked-locus/sites.tsv) occupies the position next to the HMG-CoA synthase candidate where these Danish bins have the epoxidase, and the sequence spans that boundary without gaps. A translated search found no close epoxidase elsewhere in those assemblies.

## Limitations

These are metagenome-assembled bins, and their contigs have not been checked against raw reads. The epoxidase is a candidate by profile score and length; nothing here measures its substrate or shows that it is active, and an inactive or differently acting epoxidase remains possible. Three bins from two samples are not independent field observations. Gene order in one assembly cannot establish genome-wide absence in another: a US bin carrying the same alternative neighbor also has an epoxidase on a separate fragment. The trees use overlapping data, several sequences fail composition tests, and no rooted estimate of gain, loss or transfer direction was made. Nothing here identifies a reaction, a product or an oxygen requirement.

## Next steps

Validate the three Danish loci against raw reads. The parent samples were sequenced on Oxford Nanopore PromethION, so single molecules long enough to span an 8 kb locus should exist: ERR11571143 for MFD02416 and ERR11594399 for MFD05502, 146 GB and 129 GB. The interrupted epoxidase in GCA_963796685.1 is the first thing to check, since a frameshift that disappears in the reads would be an assembly artifact and one that survives would be a real disruption of the epoxidase these bins are said to carry. Separately, compare the products of a linked Danish locus with those of the Swedish arrangement; before interpreting a Swedish negative, look for a more complete genome of that lineage.
