# Checking site conservation and the squalene pose

## Inputs

This analysis uses the [genome panel](../2026-12-20-reference-u32-association/panel.tsv), [calls](../2026-12-20-reference-u32-association/calls.tsv) and [reference digests](../2026-12-20-reference-u32-association/references.sha256) from the companion study. It examines a structure already generated in the [Boltz-2 analysis](../../findings/2026-12-18-u32-two-cluster-architecture.md). The analysis date was 20 December 2026. Original sequence and model inputs remain subject to their source terms.

Run from this directory. Python 3.12 and [requirements.lock](requirements.lock) specify the analysis environment. The companion [uv.lock](../2026-12-20-reference-u32-association/uv.lock) covers the sequence and ligand measurements. The fold comparison below also uses tmtools.

```sh
set -eu
A=../2026-12-20-reference-u32-association
uv sync --project "$A" --locked --python 3.12
P="$A/.venv/bin/python"
"$P" compare.py
"$P" pose.py
T="$(mktemp -d)"
"$P" plot.py "$T/distances.svg"
cmp distances.svg "$T/distances.svg"
```

To repeat the alignments, first run the full [genome workflow](../2026-12-20-reference-u32-association/METHODS.md) and retain its scratch directory `$D`. Use the same shell or set `D` to its absolute path.

```sh
"$P" compare.py --work "$D" --out "$T"
cmp sites.tsv "$T/sites.tsv"
cmp positions.tsv "$T/positions.tsv"
```

## Site calls

[compare.py](compare.py) read the single qualifying sequence from each of 45 assemblies with Biopython 1.89 and aligned them with [PyFAMSA](https://pyfamsa.readthedocs.io/) 0.7.0, one thread, first with the UPGMA guide tree and then with single linkage. Results use the 425 residues of GCA_963677705.1 protein `c0_3633` as coordinates. The alignment checks compare residue identity at the eight proposed ligands only. Insertions relative to the reference have no row in [positions.tsv](positions.tsv). Group 0 lacks a conventional epoxidase hit and group 1 has a hit. No ungapped reference column had disjoint residue sets in these two groups. That observation does not exclude specificity from combinations of residues or insertions.

We counted the unaligned motif `C....C..C..C` anywhere in each sequence. Each dot stands for one residue. The controls were *E. coli* UbiU ([P45527](https://www.uniprot.org/uniprotkb/P45527/entry)), UbiV ([P45475](https://www.uniprot.org/uniprotkb/P45475/entry)), TrhP ([P76403](https://www.uniprot.org/uniprotkb/P76403/entry)) and RlhA ([P76104](https://www.uniprot.org/uniprotkb/P76104/entry)). The spacing check did not require aligning these distant sequences. An absent motif does not imply an absent metal site. The four examples do not sample the full U32 family.

The neighboring protein was defined by two domains in a single gene call directly beside U32, as described in the [companion methods](../2026-12-20-reference-u32-association/METHODS.md). A chorismate mutase-like domain can have a [regulatory role](https://pmc.ncbi.nlm.nih.gov/articles/PMC3403423/). Neither domain annotation nor proximity establishes local prephenate synthesis. The [ubiquinone study](https://doi.org/10.1073/pnas.2321242121) traced the oxygen and proposed a reaction mechanism. Its electron acceptor and the role of iron in that mechanism remain uncertain.

## Comparison with known U32 proteins

[folds.py](folds.py) uses [TM-align](https://doi.org/10.1093/nar/gki524) through tmtools 0.3.0. We compared chain A of the archived Boltz-2 squalene model to four [AlphaFold DB](https://alphafold.ebi.ac.uk/) version 6 monomers. [Model identifiers, links and digests](controls.tsv) identify the exact controls. The deposited predictions were made by Google DeepMind and EMBL-EBI and are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

The primary comparison used every alpha carbon, with the squalene model first. We normalized all scores to the same 425-residue reference because the comparison proteins have different lengths. Higher TM-scores indicate a closer overall structural match. [The table](folds.tsv) also gives scores normalized to each comparison protein, the aligned residue count and the root mean square deviation in ångströms. These are whole-chain comparisons and do not score active sites.

We repeated the comparison with reversed input order, the ligand-free reference and a filter that kept only control residues with local confidence (pLDDT) ≥70. All combinations appear in the table. The filtered version concatenates retained positions and is only a sensitivity check. The [two backbone traces](backbones.tsv) contain offsets from the first alpha carbon in thousandths of an ångström. This keeps the calculation reproducible without regenerating a structure.

```sh
uv run --no-project --python 3.12 --with-requirements requirements.lock python folds.py --cache "$T/controls" --out "$T"
cmp folds.tsv "$T/folds.tsv"
```

The first run downloads four models and verifies their digests. To extract the traces again, supply the archived PDB paths with `--squalene` and `--apo`. The ligand-free input was [u32_apo.yaml](../2026-12-18-u32-two-cluster-architecture/u32_apo.yaml). The script checks both PDB digests. Minor numerical differences can occur across platforms.

## Geometry

[pose.py](pose.py) measured the archived `u32_sf4_squalene_model_0.pdb` corresponding to the [published input](../2026-12-18-u32-two-cluster-architecture/u32_sf4_squalene.yaml). The SHA-256 of that model was `9653b3088bd551cdd352ab4919e05a7b7ed07663d00a9d085155665b0e2f3157`. Only this pose was evaluated. A new prediction may differ.

The script checked the PDB carbon connectivity against the input structure. Double-bond positions were taken from the input SMILES in serial order, using the six pairs enumerated in the script. For each pair it measured the shortest Euclidean distance from either carbon to any iron of each cluster. No sulfur atoms entered that distance. Metal contacts used the closest cysteine sulfur or histidine ring nitrogen at each candidate position. Ligand contacts used the closest protein atom per residue within 4.5 Å of a ligand carbon. Of 27 contact positions, 14 were invariant across the 45 sequences.

[offsets.tsv](offsets.tsv) stores derived offsets in ångströms from the first iron in chain B. It contains the 30 carbons in chain D, all eight irons in B and C, candidate donor atoms and the closest atom for each contacting residue in A. The index for D is the carbon's one-based position in the supplied SMILES. For the other chains it is the residue index. The default run checks every listed distance against these offsets, allowing rounding to three decimals. This compact table permits distance checks without a new model run. It cannot verify whether a residue was omitted from the contact list or recover the full structure.

With a copy of the original PDB, the following command regenerates the distance tables and the offsets. It expects the alignment tables in the output directory from the preceding step.

```sh
"$P" pose.py --pdb "$MODEL_PDB" --out "$T"
for t in alkenes.tsv coordination.tsv contacts.tsv offsets.tsv
do
  cmp "$t" "$T/$t"
done
```

A distance to iron is a geometric description. It provides no catalytic cutoff or estimate of the energy required for the reaction.
