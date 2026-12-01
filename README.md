# Tunisian influenza A(H3N2) HA characterization

This repository accompanies the characterization of Tunisian influenza A(H3N2)
hemagglutinin (HA) sequences collected during the 2025/2026 season, with a focus
on subclade K.

The verified components cover Nextclade characterization from the prepared
coding-sequence set, substitution-frequency tables, a reconstruction of the
original alignment and export of ancestral branch annotations. The original
IQ-TREE inference commands are also documented. Reproduction boundaries and
outstanding components are stated below.

## Study sequence sets

| Dataset | Composition | Purpose |
|---|---|---|
| Tunisian HA collection | 39 sequences: 37 K, one J.2.2 and one J.2.4.2 | Describe the curated Tunisian collection |
| Phylogenetic dataset | 67 sequences: 39 Tunisian, 26 international comparators and two vaccine references | Place Tunisian viruses in a selected international HA context |
| Substitution-frequency subset | 37 Tunisian K sequences | Count amino acid differences from A/Darwin/6/2021 |

Distinct strains sharing identical HA sequences remain distinct observations.
Repeated database records for the same strain were curated before constructing
the retained sequence set and accession list. These selected sequence sets are
not representative samples of all influenza detections in Tunisia.

## Sequence access and prepared input

The phylogenetic sequence set is identified by GISAID EPI_SET_261027se:
https://doi.org/10.55876/gis8.261027se

Retrieve study sequences through GISAID and acknowledge their contributors in
accordance with its access and data-sharing requirements. Raw GISAID sequences,
alignments and exports containing sequence data are not redistributed here.

The workflow starts from `HA_67_sequences_CDS_1701nt.fasta`, containing the final
curated 67 HA coding sequences standardized to 1,701 nucleotides. Headers must
include strain names and EPI_ISL accessions. The 37 Tunisian K accessions are
listed in `data_example/Tunisian_K_37_accessions.txt`.

The original characterization used Nextclade Web v3.26.0 with:

- Dataset: `nextstrain/flu/h3n2/ha/EPI1857216`.
- Dataset tag: `2026-08-07--07-54-41Z`.
- Reference: A/Darwin/6/2021, HA accession EPI1857216.

The GISAID EPI_SET identifies the study sequences; the Nextclade dataset
identifies the reference and classification resources.

## Software and reproduction provenance

| Component | Version or specification |
|---|---|
| Nextclade Web used for the original characterization | 3.26.0 |
| Nextclade CLI used for the verified revision-stage reproduction | 3.26.0, with the dataset tag above |
| MAFFT | 7.526 |
| IQ-TREE | 3.1.2 |
| Python used for revision-stage verification | 3.12.14 |
| Python packages for optional frequency plots | NumPy 2.3.5; Matplotlib 3.10.8 |

The Python versions describe the checked reproduction environment, not a
recovered historical Python environment. Scripts 02, 06, 07 and 08 use the
Python standard library. Script 03 additionally requires Matplotlib and its
dependencies, documented in `environment/requirements.txt`. Nextclade, MAFFT
and IQ-TREE are installed separately from Python packages.

Scripts 01 and 08 were prepared during revision and checked against the original
study outputs. They are not presented as recovered historical processing
scripts. The exact historical MAFFT command was not recovered; the documented
reconstruction produces an alignment byte-for-byte identical to the original.
The original IQ-TREE commands are identified separately in the phylogenetic
workflow.

## Execution order

Run commands from the repository root. Detailed input requirements and output
descriptions are in [data_example/README_data.md](data_example/README_data.md).

### 1. Generate the versioned Nextclade export

```bash
bash scripts/01_run_nextclade_HA.sh HA_67_sequences_CDS_1701nt.fasta
```

Script 01 requires Nextclade 3.26.0 and the exact dataset tag listed above. It
checks the reference, runs characterization and writes `results/nextclade_HA.tsv`,
`results/nextclade_HA.json` and `results/nextclade_run_provenance.json`. The latter
records versions, input/output hashes and summary counts. It does not select
strains or prepare coding sequences.

For the retained 67-sequence study input, the revision-stage CLI output matched
the original export for subclade assignments, quality-control status and amino
acid substitution calls. An existing study TSV export can instead be placed at
`results/nextclade_HA.tsv`, after which the workflow starts at step 2.

### 2. Extract, annotate and tabulate Tunisian K substitutions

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

For the checked study input, these commands reproduce:

- 37 Tunisian K sequences.
- 33 distinct amino acid substitutions relative to A/Darwin/6/2021.
- 17 high-frequency substitutions, present in at least 36 of 37 sequences.
- Fifteen substitutions in 37/37 sequences; HA1:S144N and HA1:I223V in 36/37.

Every record and field of the complete generated
`Supplementary_Table_S4_HA_substitutions.csv` matched the repository table.
Script 02 also exports a substitution presence/absence matrix and input hashes.

The legacy CSV field `Main_substitution`, filenames containing `main` or `Main`,
and option `--main-only` refer to the same descriptive high-frequency threshold.
Their names are retained for compatibility between the published scripts.

HA1 antigenic-site annotations follow Table 3 of Lees et al. (2010), DOI
https://doi.org/10.1093/bioinformatics/btq160, distinguishing previously identified
residues from proposed additional assignments. The HA1 A-E definitions are not
applied to the signal peptide or HA2. Site location does not demonstrate altered
antigenicity. Differences from Darwin are not necessarily changes acquired
specifically during the emergence of K.

### 3. Optionally generate frequency plots

Install the plotting dependencies in an appropriate Python environment:

```bash
python3 -m pip install -r environment/requirements.txt

python3 scripts/03_generate_lollipop_HA.py \
  --input results/HA_Tunisia_mutation_counts.csv \
  --out-prefix results/Figure_HA_lollipop

python3 scripts/03_generate_lollipop_HA.py \
  --input results/HA_Tunisia_mutation_counts.csv \
  --main-only \
  --out-prefix results/Figure_HA_high_frequency
```

The first plot displays all 33 substitutions; the second displays the 17
high-frequency substitutions. PNG, PDF and SVG files are exported. These plots
do not reproduce the complete layout and antigenic-site colour annotations of
manuscript Figure 4.

### 4. Align sequences, infer the phylogeny and export ancestral annotations

Follow [PHYLOGENETIC_WORKFLOW.md](PHYLOGENETIC_WORKFLOW.md). It provides:

- A MAFFT v7.526 command verified to reproduce the original 67-by-1,701-nucleotide
  alignment, with input and alignment SHA256 hashes.
- The original IQ-TREE v3.1.2 maximum-likelihood command, including model
  selection, 1,000 ultrafast bootstrap replicates with NNI refinement, 1,000
  SH-aLRT replicates and the recorded explicit ML seed.
- The original fixed-topology ancestral-state command under HKY+F+I. This
  command did not specify an explicit seed.
- Instructions for `scripts/08_export_ancestral_HA_annotations.py`, which exports
  seven branch changes, 42 marginal nucleotide-state records, an iTOL annotation
  dataset and an input-hash summary from the original IQ-TREE outputs.

The inferred tree is unrooted. The manuscript display root separates the two
J.2 vaccine references from the remaining viruses. Ancestral branch-change
directions follow this displayed orientation and are model-based estimates.
They compare reconstructed internal nodes, whereas substitution frequencies
compare observed Tunisian K sequences directly with A/Darwin/6/2021.

## Reproduction boundaries and remaining components

The published commands and scripts reproduce the checked substitution table,
provide a verified route to the original alignment from the prepared coding
sequences, and export the checked ancestral annotations. The following
components remain incomplete in this public repository:

- Executable reconstruction of sequence preparation and international
  comparator selection from the full original GISAID candidate pool. The
  selection strategy was recovered from original records and described in the
  manuscript; the workflows here start from the final curated coding sequences.
- Laboratory surveillance aggregation and figure-generation code described in
  the manuscript.
- Complete assembly of the final figures. Figure 3 annotation text is exported
  by script 08, but final tree styling and layout remain manual. Script 03
  provides frequency plots rather than the complete final Figure 4 layout.
- Synchronization of all supplementary metadata and surveillance tables with
  the final submitted manuscript. Script 07 generates the HA substitution table;
  it does not generate the other supplementary tables.

Complete end-to-end reproduction of every manuscript analysis and final figure
is therefore not claimed. Once the remaining repository updates are complete,
record the exact submitted commit or release identifier in the manuscript so
that readers can identify the corresponding fixed version.
