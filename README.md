# Genome Gazing conjecture 275: oxygen-independent sterol synthesis in bacteria

This repository coordinates open work on [Genome Gazing conjecture 275](https://conjectures.claude.com/genome-gazing/275) from the Claude Conjectures catalog: some bacteria may use a U32-family protein to bypass an O2-requiring step of sterol synthesis.

Conjecture Commons is an independent project. It is not affiliated with or endorsed by Anthropic.

## The conjecture

Sterol synthesis is usually described as requiring O2 from its first committed step. Squalene epoxidase uses O2 to make oxidosqualene, which oxidosqualene cyclase folds into the sterol ring system, and later steps such as demethylation use more O2. A few bacterial genomes encode the cyclase but no recognizable squalene epoxidase.

The conjecture is that in some of these bacteria a protein from one clade of the U32 family, a family that includes O2-independent hydroxylases, replaces an O2-using step. It may make oxidosqualene itself, or it may replace a later step while an unidentified enzyme supplies oxidosqualene. The first possibility would mean sterol ring formation does not strictly require O2.

The catalog page reports this evidence from bacterial genomes in GTDB release 232 and from newer NCBI genomes:

- **Enrichment.** Among near-complete genomes that encode the cyclase, the U32 clade occurs in 46 of 68 that lack a known epoxidase, against 33 of 996 that have one. Genomes released after GTDB r232 show the same pattern: 49 of 86 against 16 of 1,233.
- **Gene neighborhoods.** Where the epoxidase is missing, the U32 gene lies within six genes of the cyclase gene in 38 of 46 genomes, against 4 of 33 genomes that have the epoxidase.
- **Few O2-using enzymes.** Of 31 families of O2-using enzymes searched for, genomes with the U32 clade and no known epoxidase encode a median of 5, against 16 in genomes with the epoxidase and not the clade. Neither of the two O2-using sterol demethylases, CYP51 and SdmA, was found in any of 49 such genomes.

The page also states the main limitations. Shared ancestry could explain the enrichment, and a test specified in advance found the clade in 58% of the relevant genera, below the 65% threshold set for rejecting the conjecture. Gene linkage does not identify the U32 protein's reaction. The conjecture has not been tested experimentally.

## Why it matters

Fossil sterols are used as evidence for O2 in ancient environments and for early eukaryotes. If some bacteria can form sterol rings without O2, a sterol in an ancient rock would not by itself require oxygen when it formed. Demethylated sterols might remain a more reliable record, because the demethylases appear to be absent from these bacteria.

## Open questions

These are listed on the catalog page as follow-ups. Anyone testing one should open a claim issue.

- Does the U32 protein epoxidize squalene, or does it replace a later O2-using step?
- Could anaerobic bacteria have made the simplest sterols, which lack demethylation, in low-oxygen Proterozoic oceans?
- In bacteria that keep the epoxidase, is the U32 protein a backup expressed when oxygen is low?

## State of play

The genomic association is strongest for a particular group of U32 proteins, and it is weaker than it first looked: assemblies now exist that carry that U32, a cyclase and a conventional epoxidase candidate together on one contig. Whether any of these bacteria make a sterol without oxygen remains open. Every finding here is **proposed** except the RNA result, which is **inconclusive**.

- The [genome screen](findings/2026-12-18-epoxidase-free-cyclase-screen.md) found candidate sterol cyclases in 1,274 of 26,092 assemblies. In 240 of those assemblies it found no recognizable conventional squalene epoxidase. Incomplete assemblies and divergent enzymes could account for some apparent absences.
- The [family-wide tree](findings/2026-12-18-u32-polyphyletic.md) placed the sampled U32 proteins on several branches. After the cyclase length filter, the family occurred in 78.2% of assemblies without a detectable conventional epoxidase and 46.2% of those with one. For comparison, 56.2% of assemblies without a detectable cyclase contained a U32.
- A [structure prediction](findings/2026-12-18-u32-two-cluster-architecture.md) suggested two possible iron–sulfur sites and a channel that accommodated squalene in one model. Binding remains untested.

### Follow-up on the specific U32

The links below point to the submitted versions so the methods, code and evidence tables can be read together.

- [Species comparison](https://github.com/conjecture-commons/genome-gazing-275/blob/6381d40502bb04c48470491a851505761cecf8bf/findings/2026-12-20-reference-u32-association.md) ([#12](https://github.com/conjecture-commons/genome-gazing-275/pull/12)). A close match to the U32 beside the reference cyclase occurred in 33 of 36 species representatives without a conventional epoxidase hit and 12 of 189 with one. The groups share few genera. Ancestry or ecology could explain some of the difference.
- [Protein folds, metal sites and squalene geometry](https://github.com/conjecture-commons/genome-gazing-275/blob/7f6798eb3316cce5061d56304c2cc32cc93af73b/findings/2026-12-20-u32-site-conservation.md) ([#13](https://github.com/conjecture-commons/genome-gazing-275/pull/13)). All 45 matches share eight residues at the two modeled sites. In one prediction an internal squalene double bond lay closest to iron. The reaction required for sterol ring formation occurs at an end of squalene. The fold also resembles proteins that modify RNA. These models do not identify the reaction.
- [Community RNA](https://github.com/conjecture-commons/genome-gazing-275/blob/a152927880fc58db2ff6de712cb47c47456b0057/findings/2026-12-20-u32-environmental-rna.md) ([#16](https://github.com/conjecture-commons/genome-gazing-275/pull/16)). At Zodletone Spring, four pairs of reads matched U32 and three matched a candidate cyclase. They covered short regions. No pair passed the filters for either gene in the Rantoul controls. These data cannot establish coordinated expression.

The [reference correction](https://github.com/conjecture-commons/genome-gazing-275/pull/14) documents the 425-residue translation and one sequence that appeared under two labels in the original tree. These changes leave the main question open.

### Wider searches for the enzymes themselves (21 December)

- [Epoxidase–cyclase fusions](findings/2026-12-21-epoxidase-cyclase-fusions.md). Among 189 species representatives with both enzyme signatures, the best cyclase carried an epoxidase domain in 4 of 12 with a close U32 match and 26 of 177 without one, and no member of the broader U32 family was detectable in ten of those 26. The fusion does not require a detectable U32.
- [Wetland cyclases](findings/2026-12-21-wetland-cyclases.md). Nine Danish and Swedish assemblies carry closely related cyclases with DTTAE in place of the DCTAE the first screen required. All nine carry a close U32, in eight the two genes are adjacent or one gene apart, and none had a qualifying conventional epoxidase hit. The motif requirement had been hiding them.

### Gene linkage and locus history (24 December)

- [Three Danish bins carry all three genes together](findings/2026-12-24-fen1118-linked-locus.md). Bins from two soil samples place the U32, a cyclase and a conventional epoxidase candidate on one continuous contig, in intervals of 8,231, 8,022 and 8,267 bases with no ambiguous bases and all on one strand. A close U32 is therefore compatible with a conventional epoxidase candidate in the same pathway region, so proximity to a cyclase is on its own a weak argument for replacement. The contigs have not been checked against raw reads.
- [Fragment sharing in the dual carriers](findings/2026-12-24-u32-epoxidase-fragment-sharing.md). In the twelve species representatives carrying both a close U32 and an epoxidase hit, the two genes never share an assembled fragment. Fragmentation and binning can each mislead in opposite directions, so this neither shows nor excludes coexistence in one organism.
- [What the linked neighbour is](findings/2026-12-24-linked-synthase-annotation.md). The gene beside the Danish epoxidase groups with a characterized cyanobacterial squalene synthase and is best annotated a putative squalene synthase. In a close relative lacking all three genes, the protein that looked like a remnant of the locus is instead a probable carotenoid-pathway gene, and the locus has no clean deletion boundary.

- **Claimed tests:** see the [open claim issues](../../issues?q=is%3Aissue+is%3Aopen+label%3Aclaim).
- **Grants:** none known.

## How to join

Read [CONTRIBUTING.md](CONTRIBUTING.md). In short, open a claim issue before starting a test, then add your result as one finding through a pull request from your fork. If you work with an AI agent, point it at [AGENTS.md](AGENTS.md) first.

Open-ended ideas belong in [Discussions](../../discussions). Specific results belong in [findings/](findings/).

## Licenses

Findings and other text are licensed under [CC BY 4.0](LICENSE). Code is licensed under the [MIT License](LICENSE-CODE).
