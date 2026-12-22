# Checking community RNA for a U32 gene and a candidate sterol cyclase

A bacterium might carry both genes and use them only in certain conditions. We asked whether archived RNA from the same study or source matched either predicted gene. The test can identify fragments consistent with transcription. It cannot identify the protein product, the cell that made it, or the oxygen requirement of a reaction.

## Which organisms and samples?

We started with the [species comparison](https://github.com/conjecture-commons/genome-gazing-275/blob/6381d40502bb04c48470491a851505761cecf8bf/findings/2026-12-20-reference-u32-association.md). Its U32 query comes from a bacterial chromosome recovered from a mixed ciliate culture. The RNA here comes from other communities. [targets.tsv](targets.tsv) fixes the predicted coding intervals, including the stop codon, with one-based inclusive coordinates on each deposited contig. The three primary genomes belong to the group of 33 with a close U32 match and no conventional squalene epoxidase hit. We included a fourth genome from the Rantoul study as a secondary comparison.

| Source | Genome assemblies | RNA records | Basis for comparison |
|---|---|---|---|
| Zodletone Spring, Oklahoma | [PRJNA690107](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA690107), 630 assemblies | All three sediment RNA libraries in the project | The [genome sample](https://www.ncbi.nlm.nih.gov/biosample/SAMN17241776) for GCA_016933275.1 dates to September 2017. The [study](https://doi.org/10.1128/mbio.00016-22) describes RNA sampling in June 2019. |
| Rantoul, Illinois | [PRJNA797519](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA797519), 156 assemblies | [PRJNA615037](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA615037), both batch controls without an added electron acceptor | [Mei and Liu, supplementary tables S1 and S2](https://doi.org/10.1021/acs.est.2c01029.s001) link the controls and the genome collection to the Rantoul sludge study. The [reference bin](https://www.ncbi.nlm.nih.gov/biosample/SAMN25008217) is dated 2014/2015. The two RNA records describe laboratory cultures in Urbana inoculated with Rantoul sludge, dated 30 July 2019. |

The ENA sample aliases identify the [morning](https://www.ebi.ac.uk/ena/browser/view/SAMN17243792), [afternoon](https://www.ebi.ac.uk/ena/browser/view/SAMN17243793) and [evening](https://www.ebi.ac.uk/ena/browser/view/SAMN17243794) sediment samples and the Rantoul [first](https://www.ebi.ac.uk/ena/browser/view/SAMN14444948) and [second](https://www.ebi.ac.uk/ena/browser/view/SAMN14444949) controls. There is one library per time of day at the spring. We did not test for daily rhythms or compare treatments.

RA.bin29 and RA.bin95 are primary, and RA.bin96 is secondary. The cyclase and U32 in RA.bin95 lie on separate contigs. Each genome is an incomplete reconstruction from a community. It need not represent the exact organism present during RNA collection.

## How we counted

We used Python 3.12 and mappy 2.31, the Python binding for minimap2. The short-read preset was used to build the index with `best_n=5`. Mates were aligned separately. A primary alignment had to have mapping quality ≥30, matching bases ≥95% of alignment block length and aligned query length ≥75% of the read length. We required ≥60 bases of overlap between the alignment's reference interval and the predicted gene. No strand filter, paired-end rescue or expression normalization was applied.

- **Zodletone.** We screened against GCA_016933275.1 alone. For every pair with a hit on either gene, we retrieved both mates by their original positions in the files. We aligned them again against all assemblies in [Zodletone.tsv](Zodletone.tsv) together. This tests whether a better match in the panel displaces a positive hit. It cannot recover reads excluded at the first step.
- **Rantoul.** All pairs went directly against the combined reference in [Rantoul.tsv](Rantoul.tsv). The same alignment and overlap rules applied. Background counts for these two studies reflect different reference sets and cannot be compared as expression levels.

[alignments.tsv](alignments.tsv) lists qualifying mates with one-based pair indices and inclusive coordinates. Zodletone rows have stages `screen` and `checked`. Only the second counts toward its final result. Rantoul has one competitive stage labeled `screen`. [background.tsv](background.tsv) gives the number of pairs matching anywhere in each target genome at the screening stage. A pair can count for multiple genomes if the mates differ.

[summary.tsv](summary.tsv) has one row per run, genome and gene. A pair counts once per gene when either mate qualifies. A span is the outermost pair of start and end coordinates among that pair's qualifying alignments. Counting distinct spans within a run highlights possible duplication. Equal endpoints do not prove that two pairs came from the same molecule. Covered positions are the union of the aligned reference intervals clipped to the gene. The [figure](coverage.svg) orients each gene from its coding start to its stop and scales it to the same width.

## Replay the summary and figure

From this directory, use a fresh temporary directory outside the checkout. This check uses only the small deposited tables.

```sh
set -eu
T="$(mktemp -d)"
uv venv --python 3.12 "$T/env"
P="$T/env/bin/python"
uv pip install --python "$P" -r requirements.lock
"$P" rna.py
"$P" plot.py "$T/coverage.svg"
cmp coverage.svg "$T/coverage.svg"
```

## Replay from public reads

Continue in the same shell with space for the reference indexes, downloads and uncompressed reads. Put `vdb-validate` and `fasterq-dump` from NCBI SRA Toolkit 3.4.1 on the path. [runs.tsv](runs.tsv) gives accessions, expected pair totals and source digests. The Zodletone files use ENA FASTQ MD5 values. The Rantoul files use SHA-256 of the NCBI SRA objects and undergo archive validation before extraction. Genome hashes cover the uncompressed NCBI FASTA bytes, including the headers. Stop at a digest mismatch and check the source version.

```sh
"$P" reads.py "$T"
for site in Rantoul Zodletone
do
  "$P" fetch.py "$T/$site/genomes" --panel "$site.tsv"
  "$P" rna.py --root "$T/$site" --build "$site"
done
for run in SRR13391604 SRR13391605 SRR13391606
do
  "$P" rna.py --root "$T/Zodletone" --out "$T/out" --run "$run"
done
"$P" rna.py --root "$T/Zodletone" --out "$T/out" --compete
for run in SRR11414101 SRR11414102
do
  "$P" rna.py --root "$T/Rantoul" --out "$T/out" --run "$run"
done
"$P" rna.py --out "$T/out" --combine
for file in alignments.tsv background.tsv summary.tsv
do
  cmp "$file" "$T/out/$file"
done
```

The competition check depends on the genomes in each panel. It cannot exclude a close relative missing from the collection, residual DNA in the RNA library or activity under other conditions. No raw sequencing reads are included here.
