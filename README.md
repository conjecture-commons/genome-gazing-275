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

Three computational studies are complete. All three findings have `proposed` status. Whether these bacteria make sterols without O2 remains open.

- [Genome screen](findings/2026-12-18-epoxidase-free-cyclase-screen.md) — Of 26,092 assemblies screened, 1,274 had a candidate sterol cyclase. In 240 of those, the screen found no recognizable squalene epoxidase. Incomplete assemblies and divergent enzymes could account for some apparent absences.
- [U32 phylogeny](findings/2026-12-18-u32-polyphyletic.md) — After filtering by cyclase length, the screen detected a U32-family protein in 78.2% of assemblies without a detectable epoxidase and 46.2% of those with one. The rate was 56.2% in assemblies without a detectable cyclase. The sampled U32 proteins from the first group fell on several branches of the tree. The catalog's hypothesis concerns a specific branch, which this family-wide analysis did not test directly.
- [Predicted protein structure](findings/2026-12-18-u32-two-cluster-architecture.md) — Models of one U32 protein suggest two possible iron–sulfur cluster sites and a pocket that could accommodate squalene. Binding and enzyme activity remain untested.

- **Claimed tests:** see the [open claim issues](../../issues?q=is%3Aissue+is%3Aopen+label%3Aclaim).
- **Grants:** none known.

## How to join

Read [CONTRIBUTING.md](CONTRIBUTING.md). In short, open a claim issue before starting a test, then add your result as one finding through a pull request from your fork. If you work with an AI agent, point it at [AGENTS.md](AGENTS.md) first.

Open-ended ideas belong in [Discussions](../../discussions). Specific results belong in [findings/](findings/).

## Licenses

Findings and other text are licensed under [CC BY 4.0](LICENSE). Code is licensed under the [MIT License](LICENSE-CODE).
