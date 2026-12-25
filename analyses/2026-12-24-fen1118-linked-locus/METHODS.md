# A linked U32, cyclase and epoxidase locus in Danish fen bins

Run from this directory with Python 3.12 and the pins in [requirements.lock](requirements.lock). The stages were run individually and reuse the caches built by the [reference analysis](../2026-12-20-reference-u32-association/METHODS.md): the U32 panel, the Pfam profiles, Swiss-Prot and the IQ-TREE binaries. Replaying replaces the derived tables here. `fen_history.sh` drives the stages in order.

```sh
bash fen_history.sh
```

## Panel and gene calls

The family panel comes from the [GTDB r232 bacterial taxonomy](https://data.gtdb.ecogenomic.org/releases/release232/232.0/bac120_taxonomy_r232.tsv.gz). [panel.tsv](panel.tsv), rows 2–32, holds all 16 Fen-1118 assemblies, 11 Fen-1137 species representatives and four FEN-1088 assemblies. This is a selected family comparison: neither assembly counts nor bootstrap replicates count independent environments. Genomic FASTA and assembly reports came from NCBI Datasets, with FASTA checksums verified against the included MD5 manifests.

[hits.tsv](hits.tsv) uses the reference screen's gene caller, Pyrodigal 3.7.1, trained separately per assembly on sequences longer than 500 bases. PyHMMER 0.12.3 phmmer against the JUD81 U32 requires ≥450 bits with Z=1,000,000 and E ≤100. PF13243 requires ≥100 bits with DCTAE or DTTAE, and PF08491 requires ≥30 bits, both at E ≤10⁻⁵. **These are candidates, not assignments.** Rows 24–26 of panel.tsv give the three continuous, unambiguous intervals of 8,231, 8,022 and 8,267 bases, with the `ambiguous`, `same_strand` and `nearest_end_bp` columns. [alternate.tsv](alternate.tsv), lines 2–10, confirms all nine predictions in metagenome mode, with a 36-base cyclase start difference for GCA_963824555.1; both modes use the same DNA. None of the three accessions occurs in the earlier screen table. The NCBI GFF download returned no GFF files.

[windows.tsv](windows.tsv), lines 2–44, gives the gene order, with reverse strands reoriented to the U32. The two short DUF35-like predictions in GCA_963824555.1 are shown as one region. [context.tsv](context.tsv) and [family.tsv](family.tsv) carry the wider neighborhood, and [neighbors.tsv](neighbors.tsv) keys the linked synthase candidates as `neighbor325`, matching the seven epoxidase accessions exactly. Reviewed-protein matching used MMseqs2 at sensitivity 7.5 and E ≤10⁻⁵; the putative squalene synthase match covers 75.1% of the query at 26.9% identity. [sites.tsv](sites.tsv), lines 2–12, records the next gene on the epoxidase-facing side of the HMG-CoA synthase match in each assembly, which is where the Swedish and Russian arrangement differs. Zero ambiguous bases refers only to the anchor–neighbor interval; the wider E2X interval has two.

[translated.tsv](translated.tsv) is a six-frame MMseqs2 search of assembled DNA with minimum ORF length 25 amino acids, sensitivity 7.5 and E ≤0.001, using the five epoxidase predictions of ≥400 amino acids. The GCA_963782545.1 query matches positions 1–181 and 169–451 in different frames in CAWCMR010000008.1. Assembly error and genuine disruption remain unresolved. A translated search of assembled DNA cannot detect missing DNA or exclude distant enzymes, and found no Swedish or Russian matches.

## Trees and split audit

[markers.tsv](markers.tsv), lines 2–51, holds the background markers: MMseqs2 revision 32b48e93affa7df07b0c4331cff06cac1741716e, ≥35% identity and ≥80% bidirectional coverage, up to one sequence per assembly, at least 25 assemblies, minimum 90 residues and at least 100 retained columns, excluding whole contigs carrying any qualifying focal hit. The first 50 by occupancy then representative ID give 15,344 columns. Single-copy clustering approximates orthology; the concatenation is a background comparison, not a known species tree.

Alignments use PyFAMSA 0.7.0 retaining columns with at most 20% gaps. Trees use IQ-TREE 2.4.0, LG+G4, 1,000 ultrafast bootstraps, seed 275. Thread count and platform can affect the inferred trees.

```sh
for a in U Uclean Umatched OSC OSCclean OSCmatched SE SEwide core coreclean corematched flank322 flank323 neighbor325
do
  iqtree2 -s "$a.faa" -m LG+G4 -B 1000 -seed 275 -T 2 --prefix "$OUT/$a"
done
```

Cyclase sequences are ≥550 and epoxidase sequences ≥400 amino acids. `SEwide` adds non-panel sequences with gaps stripped, so its starting sequences already omit some sites, and only three of the four focal bins enter that subset. [splits.tsv](splits.tsv) checks both sides of each unrooted branch and reports the strongest incompatible split when the target split is absent. **Support is for a branch, not the probability of a hypothesis.**

Matched trees use the 17 shared representatives after removing GCA_003155595.1 and GCA_050014215.1 as same-species duplicates. For the six epoxidase carriers, U32 and cyclase support the split at 81% and 59% while a conflicting background split reaches 95%; excluding GCA_964535465.1 and GCA_964616265.1, flagged by the initial composition tests, gives 96%, 79% and 99%. This sensitivity check does not eliminate all composition effects, and GCA_963824555.1 fails the recalculated background test. For the Danish trio plus bin 413 the matched U32, cyclase and background support are 97%, 99% and 100%.

[quartets.tsv](quartets.tsv) and [counts.tsv](counts.tsv) are an exploratory check counting ungapped two-versus-two residue patterns. Among 144 overlapping comparisons, grouping the last two genomes was the most frequent pattern in 140 U32 and 127 cyclase comparisons and none for the background. Shared sequences, linked genes and post hoc selection preclude treating these as independent votes. No rooted gain, loss or transfer-direction estimate was made.

The full background tree groups GCA_963723955.1, a sediment bin with no focal calls, with the MFD05502 pair at 100% ultrafast bootstrap support, inside the wider group containing MFD02416 and bin 413. The four carriers therefore do not define a split of the full background tree. The strongest PF13243 hit in that sediment bin is 47.78 bits without a qualifying motif, and a genome without the focal calls cannot enter the matched gene trees.

## Raw reads

The contigs here have not been checked against raw reads. The parent samples were sequenced on Oxford Nanopore PromethION, so single molecules can in principle span an 8 kb locus: [ERR11571143](https://www.ebi.ac.uk/ena/browser/view/ERR11571143) for MFD02416 and [ERR11594399](https://www.ebi.ac.uk/ena/browser/view/ERR11594399) for MFD05502, found through the `sample derived from` field of each bin's ENA sample record. Each bin sample records its parent there; the bin samples themselves have no read runs attached.

The runs are 146 GB and 129 GB, with mean read lengths near 3.7 kb and 5.4 kb. Measured on 2026-12-24, the ENA FTP path served about 1.2 MB/s while the AWS Open Data mirror served about 83 MB/s, so plan on the latter.

```sh
for run in ERR11571143 ERR11594399; do
  curl -fsSL -o "$run.sra" "https://sra-pub-run-odp.s3.amazonaws.com/sra/$run/$run"
done
```

Map each run against its own bins only, as in the [fragment-sharing analysis](../2026-12-24-u32-epoxidase-fragment-sharing/METHODS.md), but with minimap2 `map-ont` rather than short-read settings. Reads spanning the whole interval, not read pairs, are the observation to look for. Other community genomes can still compete for mappings, so a locus confirmed this way is confirmed for the assembly, not attributed to an organism.
