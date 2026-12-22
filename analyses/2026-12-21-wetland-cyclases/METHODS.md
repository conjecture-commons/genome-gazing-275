# Wetland cyclases and companion gene trees

Run from this directory with Python 3.12. The [reference analysis](../2026-12-20-reference-u32-association/METHODS.md) pins Biopython 1.89, Pyrodigal 3.7.1, PyHMMER 0.12.3 and pyfamsa 0.7.0. The first two checks use only the files here and Biopython.

```sh
python check.py
python compare.py
```

The first checks accession counts, tree tips against alignment IDs, and focal splits. The second verifies the companion tree comparison tables. To repeat the nine genome searches using the pinned environment, run the following from this directory with network access.

```sh
set -eu
A=../2026-12-20-reference-u32-association
D="$(mktemp -d)"
python "$A/references.py" "$D/references"
cmp "$A/references.sha256" "$D/references/references.sha256"
python "$A/fetch.py" "$D/genomes" --panel genomes.tsv
python linkage.py "$D"
```

The script verifies the nine protein hashes in unique.tsv, their DTTAE sequence, coordinates and profile calls. JUD81 c0_3633 from GCA_963677705.1 supplies the U32 reference. phmmer uses Z=1,000,000. A close match scores ≥450 bits. The epoxidase profile PF08491 is searched throughout the assembly. PF00793 and PF01817 mark DAHP synthase and chorismate mutase within six gene positions of U32. Profile hits require ≥30 bits and E ≤10⁻⁵. A blank gap means different fragments. The edge column gives bases to the nearest cyclase contig end.

## Screen and controls

The replay starts from screen.tsv, the retained comparison table. The original 9,650 protein records of 450–1,350 residues included the earlier top-three PF13243 hits and bacterial UniProtKB PF13243 matches from release 2026_04. The input included duplicates. MMseqs2 32b48e93affa7df07b0c4331cff06cac1741716e searched against full.faa with sensitivity 7, max-seqs 30 and E ≤10⁻⁵. We retained 6,207 records with ≥80% bidirectional coverage to at least one reference. The danish column is maximum reported percent identity to a qualifying Danish reference or zero when none passed. The motif flag reports DTTAE. The 60% identity cutoff is descriptive. It was applied independently of the flag. The original database search and reference selection are documented here, outside the offline checks.

samples.tsv summarizes NCBI assembly records. parent.tsv links MFD15113 to [ENA](https://www.ebi.ac.uk/ena/browser/view/ERR17627336). markers.tsv gives selected best Swiss-Prot hits from MMseqs2, sensitivity 5, E ≤10⁻⁹, ≥55% coverage of both sequences. Look near gene indices 2031, 406 and 914 in bins c.74, c.13 and c.61. Similarity alone cannot establish respiration.

ssu.tsv gives local 16S alignments from mappy 2.31 asm20. NR_137400.1 seeded locus detection. We screened 26,888 [NCBI targeted records](https://ftp.ncbi.nlm.nih.gov/refseq/TargetedLoci/Bacteria/bacteria.16SrRNA.fna.gz), keeping the top 15 alignments with at least 1,250 columns and 950 matches per locus. This reference-dependent search is approximate. cultured.tsv records separate searches of Chitinispirillum alkaliphilum and Chitinivibrio alkaliphilus at E ≤0.01. The weak PF13243 hit scored 15.34 bits versus the original 100-bit cutoff.

## Nine unrooted trees

Each .faa file is a derived alignment paired with a Newick .treefile. For a fresh run set OUT to an empty output directory. Use IQ-TREE 2.4.0. Thread count and platform can affect the inferred trees.

```sh
for a in full masked broad pass trees/CM trees/DAHP trees/OSC trees/SE trees/U32
do
  iqtree2 -s "$a.faa" -m LG+G4 -B 1000 -seed 275 -T 2 --prefix "$OUT/${a##*/}"
done
```

FAMSA alignments retain columns occupied by at least half of the sequences. full and masked compare 18 proteins with and without the region around the reference catalytic aspartate. broad adds controls from [McShea et al.](https://doi.org/10.1093/molbev/msaf203), all close matches, eligible DTTAE proteins and up to five score quantiles per best reference. Some trimmed references also occur as untrimmed database proteins. Exact sequences were collapsed. The two broader panels omit the 25 columns centered on human lanosterol synthase D455. sites.tsv uses the unmasked alignment and P48449 numbering. The Eudoraea comparator WP_169336908.1 represents one [bacterial arborane enzyme](https://pmc.ncbi.nlm.nih.gov/articles/PMC5240688/). Site matches cannot assign a product.

Of 110 sequences, 51 failed the IQ-TREE composition test at 5%. The pass tree uses the remaining 59 on the same columns. This excludes the Eudoraea control and the Guaymas Basin candidate GCA_053990415.1. Both trees retain the same eight distinct focal sequences. splits.tsv lists enclosing branches and ultrafast bootstrap percentages. The datasets overlap.

## Companion comparison

trees/inputs.tsv records gene IDs and one-based inclusive positions for U32, epoxidase (SE), cyclase (OSC), chorismate mutase (CM) and DAHP synthase (DAHP). These exploratory trees predate the wetland expansion. They address whether the two parts of predicted fusions share evolutionary history. The 36 candidates in trees/halves.tsv include secondary and additional hits beyond the primary [fusion panel](../2026-12-21-epoxidase-cyclase-fusions/METHODS.md). Domain boundaries are approximate. Standalone controls are a convenience sample.

compare.py restricts each pair to shared tips and compares unrooted splits. When several edges project to one split it retains the maximum original support. It does not recompute support after pruning. Among the 36 fusions the two halves share 22 of 33 possible nontrivial splits, 14 with ≥95% support in both trees. No strongly supported split in one conflicts with a strongly supported split in the other. CM has only 77 columns. Shared domains, shared organisms and short sequences limit independent interpretation.
