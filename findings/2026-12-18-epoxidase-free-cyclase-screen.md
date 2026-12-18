---
id: 2026-12-18-epoxidase-free-cyclase-screen
title: A screen of 26,092 genomes finds 240 sterol-type cyclases with no detectable squalene epoxidase, but a candidate alternative epoxidase in most of them
status: proposed
date: 2026-12-18
authors:
  - name: Alex Bradley
    orcid: 0000-0002-4044-2802
    affiliation: Washington University in St. Louis
agents:
  - model: Claude
    harness: Claude Code
    role: wrote and ran the screen, drafted this finding for author review
builds_on: []
claims: [1]
data:
  - https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/taxon/Myxococcota/dataset_report (current assemblies, retrieved 2026-12-17)
  - https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/taxon/Spirochaetota/dataset_report (current assemblies, retrieved 2026-12-17)
  - https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/taxon/Fibrobacterota/dataset_report (current assemblies, retrieved 2026-12-17)
  - https://www.ebi.ac.uk/interpro/entry/pfam/PF13249/ (SQHop_cyclase_N)
  - https://www.ebi.ac.uk/interpro/entry/pfam/PF13243/ (SQHop_cyclase_C)
  - https://www.ebi.ac.uk/interpro/entry/pfam/PF08491/ (squalene epoxidase, SE)
  - https://www.ebi.ac.uk/interpro/entry/pfam/PF01136/ (Peptidase_U32)
  - https://www.ebi.ac.uk/interpro/entry/pfam/PF04116/ (FA_hydroxylase)
  - https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_963677705.1/ (reference carrier genome)
code: analyses/2026-12-18-epoxidase-free-cyclase-screen/
---

## Result

Across all 26,092 current genome assemblies in Myxococcota, Spirochaetota and Fibrobacterota, 1,274 encode a sterol-type (DCTAE-motif) triterpenoid cyclase, and 240 of those encode no detectable squalene epoxidase. This is about 3.5 times the count reported on the catalog page, so the pattern is real and larger than described. However, 131 of the 240 also encode a fatty-acid-hydroxylase-superfamily protein, the family that contains the only known non-homologous alternative squalene epoxidase, and 102 of the 103 genomes without such a protein are fragmentary assemblies.

## Method

All current assemblies for the three phyla were retrieved from the NCBI Datasets API on 2026-12-17 and screened without prior annotation. Genes were called de novo with pyrodigal 3.7.1 (single-genome training, falling back to metagenomic mode where training failed). Predicted proteomes were searched with pyhmmer 0.12.3 against Pfam profiles PF13249 and PF13243 (triterpenoid cyclase, N- and C-terminal domains), PF08491 (squalene epoxidase), PF01136 (peptidase U32), PF00494 (squalene synthase), PF01817 (chorismate mutase), PF00793 (DAHP synthase) and PF04116 (fatty-acid hydroxylase), at E ≤ 1e-5.

A genome was counted as carrying a cyclase at ≥100 bits on PF13243. Each cyclase was then classified by catalytic motif: DCTAE marks an enzyme that opens an epoxide, DxDD marks one that protonates an unactivated double bond. An epoxidase was counted as present at ≥30 bits on PF08491, the threshold used by the catalog page.

Genomes were downloaded in batches of 40 and deleted after processing. The screen ran as a 12-task Slurm array on 104 cores and completed in about one hour with no download failures. Counts were recomputed independently from the combined output table; the script that does so is in the analyses folder.

## Evidence

Of 26,092 genomes screened, 2,951 carry a triterpenoid cyclase. By catalytic motif these split into 1,274 sterol-type (DCTAE), 1,346 hopene-type (DxDD) and 331 with neither motif.

Among the 1,274 sterol-type cyclases, 1,034 genomes also encode a squalene epoxidase and 240 do not. Applying a ≥550 aa length filter to exclude partial cyclase gene calls leaves 1,181 cyclases, 211 of them without an epoxidase.

By phylum, sterol-type cyclases are 1,232 in Myxococcota and 42 in Spirochaetota, with none in Fibrobacterota. Spirochaetota invert the ratio: 37 of their 42 lack an epoxidase.

Partitioning the 240 by what else they carry: 103 have a U32 protein and no fatty-acid hydroxylase, 56 have a fatty-acid hydroxylase and no U32 protein, 75 have both, and 6 have neither. Of the 103, 55 are contig-level assemblies, 47 are scaffold-level and 1 is a complete genome.

On the single complete genome in that set, GCA_963677705.1, the cyclase is 40.6% identical to human lanosterol synthase (UniProt P48449) over 640 aligned residues, carries DCTAE, lacks DxDD, and matches oxidosqualene cyclases rather than hopene or tetrahymanol cyclases at the positions corresponding to human lanosterol synthase His232, Asp455, Cys456 and Cys533. No squalene epoxidase, fatty-acid hydroxylase or cytochrome P450 was detected anywhere in its 3,902 predicted proteins. The locus GC content, 56.7%, falls inside the genome's own range (median 55.0%, 1st to 99th percentile 49.0% to 59.6%), so it is not a recent acquisition.

## Limitations

The absence of an epoxidase is a negative from homology search and is weakest exactly where the clean cases are: 102 of 103 are scaffold- or contig-level, so the gene could lie beyond a contig end. The control that would address this, checking whether other assemblies of the same species also lack the epoxidase, was not run here.

Presence of a PF04116 protein indicates a candidate alternative epoxidase, not a confirmed one. That superfamily also contains sterol desaturases and carotene hydroxylases, and the characterized alternative squalene epoxidase from it is O2-dependent, so if it explains these genomes it also removes the oxygen-independence.

A 30-bit threshold on PF08491 is permissive. Several genomes in the screened set returned 20 to 45 bit hits that are unlikely to be epoxidases, which means the epoxidase-present control group may contain false positives and the contrast may be overstated in both this screen and the catalog analysis.

No lipid was measured. Every claim here is from sequence.

## Next steps

Checking whether other assemblies of the same species also lack the epoxidase would most change confidence, since assembly fragmentation is the leading mundane explanation. After that, determining whether the PF04116 proteins in these genomes fall in the alternative-epoxidase clade or elsewhere in the superfamily.
