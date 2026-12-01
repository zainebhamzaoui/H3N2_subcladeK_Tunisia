# Input data and verified HA substitution workflow

## Study sequences and analysis subset

The phylogenetic dataset is identified by GISAID EPI_SET_261027se:
https://doi.org/10.55876/gis8.261027se

It contains 67 HA sequences: 39 Tunisian viruses, 26 international comparators
and two vaccine reference viruses. Retrieve study sequences through GISAID and
follow its access and acknowledgement requirements. Raw GISAID sequences and
alignments are not redistributed in this repository.

Only the 37 Tunisian subclade K sequences contribute to substitution frequencies.
Their curated isolate accessions are listed in
`data_example/Tunisian_K_37_accessions.txt`. The Tunisian J.2.2 and J.2.4.2
sequences are excluded from that frequency analysis. Distinct strains with
identical HA sequences remain distinct observations; repeated database records
for the same strain were curated before preparing this accession list.

## Inputs and reference resources

Run commands from the repository root. Supply the curated HA coding sequences as
`HA_67_sequences_CDS_1701nt.fasta`, with strain names and EPI_ISL accessions in
the headers. The study coding sequences were standardized to 1,701 nucleotides.
Script 01 does not select strains or trim coding regions. Sequence preparation
and alignment are described separately in `PHYLOGENETIC_WORKFLOW.md`.

The original characterization used Nextclade Web v3.26.0 with:

- Dataset: `nextstrain/flu/h3n2/ha/EPI1857216`.
- Dataset tag: `2026-08-07--07-54-41Z`.
- Reference: A/Darwin/6/2021, HA accession EPI1857216.

The GISAID EPI_SET identifies study sequences; the Nextclade dataset identifies
reference and classification resources. They are different inputs.

The revised script 01 provides a CLI reproduction using Nextclade 3.26.0 and the
same dataset tag. It was checked against the original study export: subclade
assignments, quality-control status and amino acid substitution calls matched
for all 67 records. This script was prepared during revision; it is not presented
as the historical command used for the original Web analysis.

## Software

The revision-stage Python checks used Python 3.12.14. Scripts 02, 06, 07 and 08
use the Python standard library. Script 03 additionally requires Matplotlib;
the verified Python package versions are in `environment/requirements.txt`.
Nextclade 3.26.0 is installed separately from these Python packages.

For plotting, install the listed packages in an appropriate Python environment:

```bash
python3 -m pip install -r environment/requirements.txt
```

## Run the substitution workflow

```bash
bash scripts/01_run_nextclade_HA.sh HA_67_sequences_CDS_1701nt.fasta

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

An existing study Nextclade TSV export can instead be placed at
`results/nextclade_HA.tsv`, after which the workflow starts at script 02.
Script 02 checks the curated accessions, K assignments, quality-control status
and region-specific substitution labels. It stops when unknown amino acid
positions or amino acid indels require review.

Script 01 writes `results/nextclade_HA.tsv`, `results/nextclade_HA.json` and
`results/nextclade_run_provenance.json`. The provenance file records software
and dataset versions, input and output SHA256 hashes and summary counts.
Generated exports containing GISAID sequence data should not be committed to
this public repository.

## Expected substitution results and interpretation

For the checked study input, scripts 02, 06 and 07 reproduce:

- 37 Tunisian K sequences.
- 33 distinct amino acid substitutions relative to A/Darwin/6/2021.
- 17 high-frequency substitutions, present in at least 36 of 37 sequences.
- Fifteen substitutions in 37/37 sequences; HA1:S144N and HA1:I223V in 36/37.

The complete generated `Supplementary_Table_S4_HA_substitutions.csv` was checked
against the repository table, with all records and fields matching.
Script 02 also exports a substitution presence/absence matrix and an extraction
summary with input SHA256 hashes.

The legacy CSV field `Main_substitution`, filenames containing `main` or `Main`,
and the plotting option `--main-only` refer to the same descriptive
high-frequency threshold. These names are retained for compatibility between
the published scripts. They do not indicate demonstrated biological effects.

HA1 antigenic-site annotations follow Table 3 of Lees et al. (2010),
https://doi.org/10.1093/bioinformatics/btq160, distinguishing previously
identified residues from proposed additional assignments. Sites A-E are not
assigned to the signal peptide or HA2. Location within an antigenic site does
not demonstrate altered antigenicity. Differences from A/Darwin/6/2021 are not
necessarily changes acquired specifically during the emergence of K.

## Optional frequency plots

```bash
python3 scripts/03_generate_lollipop_HA.py \
  --input results/HA_Tunisia_mutation_counts.csv \
  --out-prefix results/Figure_HA_lollipop

python3 scripts/03_generate_lollipop_HA.py \
  --input results/HA_Tunisia_mutation_counts.csv \
  --main-only \
  --out-prefix results/Figure_HA_high_frequency
```

The first command displays all 33 substitutions; the second displays the 17
high-frequency substitutions. Both commands export PNG, PDF and SVG files.
These frequency plots do not reproduce the complete layout and antigenic-site
colour annotations of the final manuscript Figure 4.

## Phylogeny and scope

`PHYLOGENETIC_WORKFLOW.md` documents the verified alignment reconstruction,
the original IQ-TREE commands and use of
`scripts/08_export_ancestral_HA_annotations.py` to export ancestral branch
changes and marginal nucleotide-state probabilities. Ancestral branch changes
and direct differences from A/Darwin/6/2021 are different comparisons.

This file documents the Nextclade-to-substitution-table workflow. It does not
claim complete reproduction of sequence selection, laboratory surveillance
analyses or final figure assembly. Sequence metadata and surveillance tables
require their respective source data and are not generated by script 07.
