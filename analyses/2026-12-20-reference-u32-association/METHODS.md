# Reproducing the genome comparison

## Question and sample

Does a close relative of the bacterial U32 protein on [OY782497.1](https://www.ncbi.nlm.nih.gov/nuccore/OY782497.1) occur more often in cyclase-bearing assemblies without a detectable conventional epoxidase? We tested the association in a fixed panel on 20 December 2026. The comparison is descriptive. It does not estimate the number of independent evolutionary transitions.

We intersected the [earlier screen](../../findings/2026-12-18-epoxidase-free-cyclase-screen.md) with [GTDB release 232](https://data.gtdb.ecogenomic.org/releases/release232/232.0/bac120_metadata_r232.tsv.gz) by exact, versioned accession after removing the GTDB prefix. We kept GTDB species representatives with CheckM2 completeness ≥90% and the original cyclase call. [panel.tsv](panel.tsv) fixes these 225 accessions. The reanalysis begins with that list and repeats the protein searches. It cannot discover genomes missed by the original screen. Species and genus are GTDB assignments. The `screen_phylum` field retains the original NCBI grouping, which can differ from GTDB.

## Run from this directory

The summary, figure and provenance checks use the shipped tables. Python 3.12 and the versions in [uv.lock](uv.lock) were used for the full analysis. The examples write into a fresh temporary directory. The working path must be on a volume with space for the assemblies.

```sh
set -eu
D="$(mktemp -d)"
uv sync --locked --python 3.12
P=.venv/bin/python
"$P" summarize.py "$D"
"$P" relatives.py "$D"
"$P" context.py
"$P" cyclases.py
"$P" origins.py
"$P" plot.py "$D/association.svg"
for t in carriers.tsv summary.tsv same_species.tsv association.svg
do
  cmp "$t" "$D/$t"
done
```

To regenerate the calls, continue in the same shell. [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/genome/), [InterPro/Pfam](https://www.ebi.ac.uk/interpro/) and [UniProt](https://www.uniprot.org/) provide the inputs. The checksums cover uncompressed FASTA and HMM bytes, including headers. The scripts stop on digest changes. Retrieve the matching archive from the source if the current download differs. Source databases retain their own terms of use.

```sh
"$P" references.py "$D/references"
cmp references.sha256 "$D/references/references.sha256"
"$P" fetch.py "$D/genomes"
"$P" screen.py "$D" --workers 4
cmp calls.tsv "$D/calls.tsv"
"$P" summarize.py "$D" --calls "$D/calls.tsv"
"$P" context.py --work "$D" --out "$D"
cmp context.tsv "$D/context.tsv"
"$P" cyclases.py --work "$D" --out "$D"
cmp cyclases.tsv "$D/cyclases.tsv"
"$P" fetch.py "$D/genomes" --panel relatives.tsv
"$P" screen.py "$D" --panel relatives.tsv --output "$D/relative_calls.tsv" --workers 4
cmp relative_calls.tsv "$D/relative_calls.tsv"
"$P" relatives.py "$D" --calls "$D/relative_calls.tsv"
cmp same_species.tsv "$D/same_species.tsv"
"$P" origins.py --cache "$D/records" --out "$D"
diff -u origins.tsv "$D/origins.tsv"
```

[origins.py](origins.py) queries live BioSample metadata through NCBI Datasets and matches source accessions against [ENA read records](https://www.ebi.ac.uk/ena/portal/api/). Submissions may change. Blank read fields mean the search did not resolve a run. The original source identifiers remain in [origins.tsv](origins.tsv).

## Calls and interpretation

[screen.py](screen.py) retained contigs longer than 500 bp, trained [Pyrodigal](https://pyrodigal.readthedocs.io/) 3.7.1 separately per assembly and translated called genes without the stop. Contig indices start at zero after filtering and gene indices at one. Coordinates in [context.tsv](context.tsv) are one-based and inclusive. The query is `c0_3633` of GCA_963677705.1, positions 4,837,688–4,838,965, a 425-residue protein. The next gene begins at 4,838,995, leaving 29 bases between the two calls.

[PyHMMER](https://pyhmmer.readthedocs.io/) 0.12.3 searched predicted proteins with six Pfam profiles, retaining reported hits at E ≤ 10⁻⁵. The screen scored each best profile hit to one decimal place before applying the cutoff. We preserved the earlier screen's thresholds for comparability.

| Profile | Rule |
|---|---|
| PF13243.13 | Best C-terminal cyclase hit ≥100 bits with DCTAE in that protein. No primary length filter. |
| PF08491.17 | Conventional squalene epoxidase (SE) ≥30 bits. `se=0` means undetected. |
| PF04116.21 | Broad fatty-acid hydroxylase marker ≥30 bits. Not specific to squalene epoxidation. |
| PF01136.27 | U32 family annotation recorded for the selected protein. It did not determine membership. |
| PF01817.28 and PF00793.28 | Chorismate mutase and DAHP synthase domains ≥30 bits on the same predicted protein. An adjacent neighbor has a gene-index difference of one. |

Two single-sequence searches used `phmmer` with a fixed effective database size of 1,000,000 proteins so that E-values were comparable. We used 450 bits for the reference U32, the single-sequence threshold in the [catalog's newer-genome screen](https://conjectures.claude.com/genome-gazing/275). A match at this score is a proxy for membership. The catalog's GTDB analysis used a custom profile. Each of the 45 primary matches was unique within its assembly at this cutoff. Scores were stored to two decimal places. The best domain covered at least 95.53% of the query. For the diatom alternative epoxidase [B7FXW1](https://www.uniprot.org/uniprotkb/B7FXW1/entry) we required E ≤ 10⁻⁵ and best-domain coverage ≥70% to exclude short local matches. This tests only close homology to that sequence.

[summarize.py](summarize.py) reports both SE groups at the primary cutoff and repeats the count at 350, 500 and 600 bits. The `restrict` rows omit the seed genus, cyclases shorter than 550 residues and estimated contamination above 5%. This gives 22/24 versus 11/166. The overlapping-genera rows are the only groups that permit within-genus comparisons. Both contain zero matches. A blank gap means the distance was unavailable. A zero profile score encodes no reported hit when none passed the search reporting threshold.

[context.py](context.py) counted an observed link when U32 and cyclase gene indices differed by at most six on one contig. No pair on the same contig was more distant. For split pairs, an optimistic lower bound on the number of steps is one plus the smaller flanking gene count on each contig, summed across the two contigs. This assumes a simple join with no overlaps, rearrangements or changed gene calls. At most four more pairs without the conventional epoxidase and six more with it could then be within six positions. The conditional ranges are 26–30 of 33 and 1–7 of 12. The figure shows observations only. In possible fusions we recorded the best domains' amino acid coordinates to distinguish two different matches from overlapping scores.

[cyclases.py](cyclases.py) checked every reported cyclase-profile hit in the 45 assemblies with U32 matches. In GCA_964346625.1 the top match scored 196.8 bits. A second match on CAYFWA010000255.1 scored 166.2 bits, carried the DCTAE motif and lay two gene positions from U32. No other assembly in this subset had two hits passing both criteria. The adjacent 476-residue prediction on PMJO01000067.1 begins at base 3 and scored only 52.6 bits. We retained the same 100-bit cutoff throughout. Counting any passing hit gave 27/33 versus 1/12. A different gene call could alter that sensitivity check.

## Additional assemblies and sample provenance

[relatives.tsv](relatives.tsv) covers all 119 GTDB r232 assemblies in the 22 genera represented by the 33 candidates, including the 33 themselves. We checked the 30 other assemblies from those species separately from the 56 in related species. This selection depends on the primary result. None of the extra assemblies entered the primary comparison. The table has a second set of SHA-256 digests and GTDB metadata fields. To reconstruct it using the original GTDB download, run these commands after fetching the genomes above.

```sh
curl -fLsS 'https://data.gtdb.ecogenomic.org/releases/release232/232.0/bac120_metadata_r232.tsv.gz' -o "$D/metadata.gz"
"$P" relatives.py "$D" --meta "$D/metadata.gz" --genomes "$D/genomes"
cmp relatives.tsv "$D/relatives.tsv"
```

[relatives.py](relatives.py) required a different BioSample and ≥90% completeness for the second assembly. Seven species with an observed link in the representative had an eligible second assembly. All seven showed the link and lacked a conventional epoxidase hit in at least one other assembly. An eighth species, represented by GCA_022709405.1 with genes on different fragments, also had a linked match. [Same-species counts](same_species.tsv)

We found source identifiers for all 33 representatives and read accessions for 25. In four species at least one eligible linked match had a disjoint list of run identifiers. In two species some matches reused an identifier. These categories can overlap. Distinct identifiers alone do not establish independent sampling. All 63 assemblies of the focal species were derived from metagenomes. Public genome records alone cannot establish culture availability.
