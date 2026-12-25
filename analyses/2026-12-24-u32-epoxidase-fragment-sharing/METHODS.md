# Fragment sharing between U32 and epoxidase calls, and read support for a proposed join

Run from this directory with Python 3.12 and the pins in [requirements.lock](requirements.lock). The rescan reuses the panel and proteome caches built by the [reference analysis](../2026-12-20-reference-u32-association/METHODS.md).

```sh
python product_audit.py
```

## The fragment audit

The input is the panel of 225 species representatives. We take the rows with an epoxidase call and a U32 score of at least 450 bits, which leaves twelve genomes, each with exactly one qualifying U32. Stored proteome hashes are checked against the panel's window table before use. Every predicted protein is then rescanned per assembly with PyHMMER 0.12.3 at E ≤10⁻⁵, requiring PF08491 ≥30 bits and PF13243 ≥100 bits with DCTAE, with scores rounded to one decimal as in the initial panel. **This rescan therefore misses divergent sequences, including the DTTAE cyclases reported separately.**

[hits.tsv](hits.tsv), lines 2–26, lists every retained hit. The additional PF08491 hit in GCA_044222475.1 also lies off the U32 fragment. [linkage.tsv](linkage.tsv), lines 2–13, gives one row per genome with four indicators: an epoxidase on the U32 fragment, a cyclase on the U32 fragment, an epoxidase sharing a fragment with a cyclase, and all three together. Their sums are 0, 1, 7 and 0. Four rows have all indicators zero. **Fragment identity alone does not imply proximity**, and fragmentation and binning can each produce a misleading answer in opposite directions. The single U32–cyclase pair is in GCA_964491625.1, with an inclusive overlap of 13876 − 13873 + 1 = 4 bases on the same strand.

[comparisons.tsv](comparisons.tsv), lines 2–43, holds local Biopython BLOSUM62 alignments with gap open −11 and extension −1; identity divides identical residues by paired residues and excludes gaps, and coordinates are one-based inclusive within the compared region.

## Source genomes and reads

[sources.tsv](sources.tsv), lines 2–7, and [parents.tsv](parents.tsv), lines 2–3, record the selected genomes and their ENA runs. The six were chosen as the Fen-1118 entries with positive cyclase calls plus the GTDB representative for the Minnesota species; **selection favored the paired locus, so these are not six independent tests of prevalence.** The two Swedish records have estimated completeness of 84.75% and 87.19%. NCBI parent fields identify the same two samples for both US rhizosphere bins, so the two read libraries are not independent field observations.

[genes.tsv](genes.tsv), lines 2–17, and [proteins.tsv](proteins.tsv) hold the gene calls and protein comparisons, reusing the panel caller on sequences longer than 500 bases with the same thresholds as above; all retained cyclases carry DCTAE. [flanks.tsv](flanks.tsv) gives best reported phmmer matches at E ≤10⁻¹⁰, which are **not orthology calls**.

[support.tsv](support.tsv), lines 2–13, and [edges.tsv](edges.tsv) hold the mapping results. Both complete runs were mapped competitively against the two bins only. A mapping is kept when it is primary, 151M, MAPQ ≥30 and NM ≤3 per mate. Mean depth counts aligned bases including overlapping mates, with no de-duplication. The background median excludes the focal fragments and fragments shorter than 4,000 bases. Junction starts count distinct exact read starts across the U32–cyclase overlap with at least 30 flanking bases each side. A direct pair connects fragments, not necessarily coding sequences. **Other community genomes could compete for these mappings.**

## The proposed join

[ends.tsv](ends.tsv), [join.tsv](join.tsv), lines 3–4 and 6, and [anchor_reads.tsv](anchor_reads.tsv), lines 2–7, hold the junction audit for GCA_964616265.1. Reverse complement CAZTTW010000514.1 before CAZTTW010000244.1. The proposed overlap differs at position 28; the left allele was used for an exploratory ungapped comparison. A negative `min_flank` means a read does not reach across the overlap. The spanning read was soft clipped in the original alignment and is counted separately from the strict pair count. Both orientations were searched for exact flanking words in all four FASTQ files; each word occurs once in the two-bin reference, with **no genome-wide uniqueness claim beyond those bins**. Quality values are as exported by SRA. **This is a post hoc candidate join and neither assembly was changed.**

## Repeating the mapping

The retained SAM files and logs suffice for the table checks. To repeat raw mapping and the exact-word search, use SRA Toolkit 3.4.1 and minimap2 2.31-r1302, and allow about 70 GB temporarily. Verify the saved hashes before repeating.

```sh
for run in SRR8464962 SRR8465028; do
  curl -fsSL -o "$run.sra" "https://sra-pub-run-odp.s3.amazonaws.com/sra/$run/$run"
  shasum -a 256 -c "$run.sha256" || exit 1
  bash fen_reads.sh "$run" || exit 1
done
python fen_ends.py
```

A separate whole-genome comparison of the Minnesota and Danish fragments used minimap2 `asm5`, keeping primary PAF columns 1–12. It gives 13,419 matches in 13,486 alignment columns and 3,539 in 3,542, the latter covering the whole Minnesota fragment. **These similarities do not establish linkage across fragments.**
