# Tunisian influenza A(H3N2) HA characterization

This repository accompanies the HA characterization of Tunisian influenza A(H3N2) viruses collected during the 2025/2026 season, with a focus on subclade K.

The repository currently documents the revised K substitution workflow and the original IQ-TREE inference commands. Complete reproduction of every manuscript analysis and final figure is not yet documented. The verified and outstanding components are distinguished below.

## Study sequence sets

- Tunisian HA collection: 39 sequences, comprising 37 K, one J.2.2 and one J.2.4.2.
- Phylogenetic dataset: 67 HA sequences, comprising the 39 Tunisian viruses, 26 international comparators and two vaccine reference viruses.
- Substitution-frequency analysis: the 37 Tunisian K sequences only, using A/Darwin/6/2021 as the reference.

Distinct strains sharing identical HA sequences remain distinct observations in the substitution-frequency analysis. Repeated database records for the same strain were curated before preparing the retained accession list.

## Sequence access and Nextclade input

The phylogenetic sequence set is identified by GISAID EPI_SET_261027se:
https://doi.org/10.55876/gis8.261027se

Raw GISAID sequences and alignments are not redistributed here. Retrieve the sequence data through GISAID under its access and acknowledgement requirements.

The version information documented for the revised HA analysis is:

- Nextclade Web v3.26.0.
- Dataset: `nextstrain/flu/h3n2/ha/EPI1857216`.
- Dataset tag: `2026-08-07--07-54-41Z`.
- Reference: A/Darwin/6/2021, HA accession EPI1857216.

The GISAID EPI_SET identifies the study sequences; the Nextclade dataset identifies the reference and classification resources. They are different inputs.

The verified substitution workflow starts from a Nextclade TSV export. Place that export at `results/nextclade_HA.tsv`. Headers must include the strain name and EPI_ISL accession. The curated list `data_example/Tunisian_K_37_accessions.txt` selects the retained 37 Tunisian K records. Script 01 is not part of the verified commands below and must not be assumed to reproduce the original Nextclade analysis without checking its configuration.

## Reproduce the substitution tables

Run from the repository root using Python 3. Scripts 02, 06 and 07 use the Python standard library.

```bash
python3 scripts/02_extract_HA_substitutions.py \
  --nextclade results/nextclade_HA.tsv \
  --accessions data_example/Tunisian_K_37_accessions.txt \
  --outdir results

python3 scripts/06_antigenic_annotation.py \
  --input results/HA_Tunisia_mutation_counts.csv \
  --output results/HA_Tunisia_antigenic_annotation.csv

python3 scripts/07_generate_supplementary_tables.py \
  --input results/HA_Tunisia_antigenic_annotation.csv \
  --outdir supplementary_tables
```

For the checked study TSV, these commands reproduce:

- 37 Tunisian K sequences.
- 33 distinct amino acid substitutions relative to A/Darwin/6/2021.
- 17 main substitutions, defined as present in at least 36 of 37 sequences.
- Fifteen substitutions in all 37 sequences; HA1:S144N and HA1:I223V in 36 of 37.

The complete generated `Supplementary_Table_S4_HA_substitutions.csv` matches the table included in the repository. Script 02 also writes the substitution presence/absence matrix and input SHA256 hashes.

HA1 antigenic-site locations follow Table 3 of Lees et al. (2010), DOI https://doi.org/10.1093/bioinformatics/btq160. Previously identified residues and proposed additional assignments are distinguished. The HA1 A-E definitions are not applied to the signal peptide or HA2. A site assignment is not experimental evidence of an antigenic effect.

## Optional substitution plots

Script 03 requires matplotlib. Its plots use the frequency table generated above:

```bash
python3 scripts/03_generate_lollipop_HA.py \
  --input results/HA_Tunisia_mutation_counts.csv \
  --out-prefix results/Figure_HA_lollipop

python3 scripts/03_generate_lollipop_HA.py \
  --input results/HA_Tunisia_mutation_counts.csv \
  --main-only \
  --out-prefix results/Figure_HA_main_substitutions
```

The default plot displays all 33 substitutions; `--main-only` displays the 17 main substitutions. These are plots of the computed frequencies. The script does not reproduce every layout and antigenic-site colour annotation of the manuscript figure.

## Phylogenetic inference and ancestral states

`PHYLOGENETIC_WORKFLOW.md` records the original IQ-TREE commands and their inputs and outputs. The original analysis used MAFFT v7.526, IQ-TREE v3.1.2, ModelFinder selection of HKY+F+I, 1,000 ultrafast bootstrap replicates with bootstrap-tree NNI refinement, and 1,000 SH-aLRT replicates. Ancestral nucleotide states were reconstructed on the fixed inferred topology.

The phylogeny is inferred as unrooted. The manuscript figure uses a display root on the branch separating the two J.2 vaccine reference viruses from the remaining viruses. Ancestral branch-change directions follow that displayed orientation and are model-based estimates. They are distinct from the direct sequence comparisons against A/Darwin/6/2021 used for substitution frequencies.

## Documentation still required for complete reproduction

- The exact historical sequence-preparation and MAFFT command have not yet been documented in the public workflow.
- The comparator-selection strategy has been recovered from the original selection records, but executable selection code and its detailed input requirements are not yet provided here.
- - Final tree figure assembly remains manual. The code exporting ancestral branch annotations and nucleotide-state probabilities is available in `scripts/08_export_ancestral_HA_annotations.py`, with instructions in `PHYLOGENETIC_WORKFLOW.md`.
- The laboratory surveillance aggregation and figure-generation scripts described in the manuscript are not included in this repository.
- Environment requirements and legacy input instructions require harmonization with the versioned workflow.

The substitution workflow above reproduces the reported frequency table from the checked intermediate TSV. It does not, by itself, reproduce the entire study from raw sequence and surveillance data. The repository should not be described as providing complete end-to-end reproduction until the outstanding components are documented and verified.
