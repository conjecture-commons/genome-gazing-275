# Rechecking the fusion calls

Run `python3 check.py` here for an offline recount. The primary unit is a GTDB species representative. The [frozen comparison](https://github.com/conjecture-commons/genome-gazing-275/tree/6381d40502bb04c48470491a851505761cecf8bf/analyses/2026-12-20-reference-u32-association) supplies the initial panel, profile checksums, genome hashes and predicted genes. This analysis uses the 189 of 225 representatives with a conventional epoxidase hit. It cannot measure prevalence in all bacteria.

## Replay

Use the [pinned instructions](https://github.com/conjecture-commons/genome-gazing-275/blob/6381d40502bb04c48470491a851505761cecf8bf/analyses/2026-12-20-reference-u32-association/METHODS.md) through the comparison of calls.tsv. Set A to that analysis directory and D to the working directory with genomes, references and predicted genes. In this directory run the following with Python 3.12 and the pinned environment.

```sh
set -eu
O="$(mktemp -d)"
P="$A/.venv/bin/python"
"$P" audit_fusions.py "$A" "$D" "$O"
cmp dual.tsv "$O/dual.tsv"
"$P" fusion_family.py "$A" "$D" "$O"
cmp family_check.tsv "$O/family_check.tsv"
"$P" check_fusion_annotations.py "$O"
diff -u annotations.tsv "$O/annotations.tsv"
```

The last step contacts NCBI Datasets. Annotation releases can change. The table includes GFF digests when available. The primary comparison uses the highest scoring PF13243 protein with a score of at least 100 bits and DCTAE in this preselected panel. Its PF08491 score must reach 30 bits, with both profiles reported at E ≤ 10⁻⁵. Reference-like U32 means at least 450 bits against the JUD81 sequence using the pinned search. The secondary check of PF01136 uses every predicted protein in fusion carriers with no broad family match in the original screen.

The panel table records the epoxidase-positive subset and its original broad family scores. An empty gap means no same-contig comparison was available. The dual table includes lower-scoring candidates and other genes from the saved predictions. Only the panel cyclase enters the primary count. The second gene call uses Pyrodigal metagenome mode. Both it and the GFF comparison allow a boundary to move inward by up to 120 bases at each end. An incidental overlapping annotation is distinct from one spanning both domains.

## DNA evidence for one candidate

GCA_964478315.1 lists SAMN06226864 among its source samples. Retrieve [SRR5189948](https://www.ncbi.nlm.nih.gov/sra/SRR5189948) from the public SRA archive. Using SRA Toolkit 3.4.1 and mappy 2.31 with Biopython 1.89, run the following with SRC pointing to the downloaded SRA file.

```sh
fasterq-dump --split-files -O "$O" "$SRC"
python3 reads.py "$D/genomes" "$O" "$O/junction.tsv"
cmp junction.tsv "$O/junction.tsv"
```

The interval on CAYZID010000359.1 is defined in coding orientation from the reverse strand gene at 81–3629 (one-based inclusive genomic coordinates). Local BLOSUM62 alignments to the separate predicted proteins c145_12 and c107_12 of GCA_964491625.1, with gap costs 11 and 1, end at amino acid 409 and start at 478 respectively. The intervening DNA spans offsets [1227, 1431) in zero-based coordinates. This estimates a linker, with no assumption about a precise protein boundary.

After a short-read screen against the coding sequence, each read was placed separately against the entire assembly. We required a primary alignment with mapping quality ≥30, ≥97% matching alignment columns and ≥85% of the query aligned. The table lists overlapping placements. Only ungapped alignments with at least 25 bases on both sides count for each cut. Distinct read starts and sequencing spots are counted separately to guard against duplicated mates. Other organisms in the community can share the sequence. A complete run covers only one library from a mixed sample.

## Base agreement

Use the same extracted FASTQ files and Python environment to compare overlapping read bases with the assembly.

```sh
python3 quality.py "$D/genomes" "$O" "$O/quality.tsv"
cmp quality.tsv "$O/quality.tsv"
```

For each placement in junction.tsv the script orients the read and its quality scores to the coding strand. It requires a unique best ungapped offset consistent with the reported edit count. Each position counts distinct SRA spot IDs with a matching or differing base at Phred quality ≥20. A spot can contribute to both columns if its mates disagree. These counts use every aligned base at the position. The spanning test above imposes additional flanks.
