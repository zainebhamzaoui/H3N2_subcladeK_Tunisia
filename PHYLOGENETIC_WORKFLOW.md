# HA phylogeny and ancestral state reconstruction

## Scope and provenance

This workflow concerns the original 67-sequence analysis: 39 Tunisian HA sequences, 26 international comparators and two vaccine reference viruses. Only HA was analyzed. The curated Tunisian collection contains 37 K viruses, one J.2.2 virus and one J.2.4.2 virus.

The information below distinguishes three kinds of evidence:

1. The maximum-likelihood and ancestral-state commands were copied from the original IQ-TREE execution records.
2. The MAFFT command below is a reconstruction verified during revision. The exact historical MAFFT command was not recovered. Running this reconstructed command on the retained 67 coding sequences produced a file identical to the original alignment.
3. Script `scripts/08_export_ancestral_HA_annotations.py` was prepared during revision and verified against the original IQ-TREE outputs. It documents the export of branch annotations and nucleotide-state probabilities; it is not claimed to be the historical processing script.

Use a new working directory for a reproduction and preserve the original inputs, logs and results. Commands below assume that the required executables are available on the command line.

## Sequence access and prepared inputs

The study sequence set is identified by GISAID EPI_SET_261027se:
https://doi.org/10.55876/gis8.261027se

Retrieve the sequences through GISAID and acknowledge their contributors according to its access and data-sharing requirements. Raw sequences and alignments are not redistributed in this repository.

The workflow starts from two prepared inputs:

- `HA_67_sequences_CDS_1701nt.fasta`: one retained HA coding sequence per curated strain, comprising the 39 Tunisian viruses, 26 international comparators and two vaccine references. Flanking non-coding sequence is excluded. Each sequence has 1,701 nucleotides, including the signal peptide, HA1, HA2 and terminal stop codon.
- `results/nextclade_HA.tsv`: Nextclade assignments for the corresponding retained accessions. Sequence headers must contain the strain name and EPI_ISL accession. The exporter matches tips by accession and stops if a tree accession is missing or repeated among the matching TSV records.

The revised Nextclade analysis used Web v3.26.0 with dataset `nextstrain/flu/h3n2/ha/EPI1857216`, tag `2026-08-07--07-54-41Z`, and reference A/Darwin/6/2021 (HA accession EPI1857216). The study EPI_SET and the Nextclade reference dataset are separate resources.

Repeated records for the same strain were curated before constructing these inputs. Distinct strains with identical HA sequences were retained. The 67-sequence alignment contains 53 distinct nucleotide profiles. Four IUPAC nucleotide symbols occur in Tunisian sequences (one W, two R and one Y) and were retained in the alignment.

The selection and curation criteria are described in the manuscript. This workflow reproduces alignment and downstream analysis from the final curated coding-sequence set; it does not implement the search and selection of comparators from the complete international candidate pool.
## Archived original outputs

The original maximum-likelihood tree is available as
[H3N2_67_SHaLRT_UFBoot.nwk](H3N2_67_SHaLRT_UFBoot.nwk).
This file is byte-for-byte identical to the original H3N2_67.treefile.
It contains 67 tips, with combined branch-support labels ordered as
SH-aLRT / ultrafast bootstrap.

To use the published tree with the original filename expected by the commands
below, create a working copy:

```bash
cp H3N2_67_SHaLRT_UFBoot.nwk H3N2_67.treefile
```

This copy changes the filename only; it does not modify the tree or its rooting.

Additional verified results are available in
[H3N2_67_ancestral_outputs.zip](H3N2_67_ancestral_outputs.zip).
After extraction, the folder H3N2_67_ancestral_outputs contains:

- H3N2_67_ASR.treefile: the original ancestral-reconstruction tree, with the
  internal node identifiers used in Supplementary Table S6.
- HA_ancestral_branch_changes.tsv: the seven annotated amino acid changes,
  including flanking nodes, codons, coding positions, nucleotide-state
  probabilities and branch-support values.
- HA_ancestral_nucleotide_probabilities.tsv: 42 records covering the three
  codon positions at both flanking nodes for each of the seven changes,
  with the reconstructed state and p_A, p_C, p_G and p_T.
- Substitutions_branches_iTOL.txt: the three exported branch annotations.
- ancestral_annotation_summary.json: subclade counts, annotation anchors
  and hashes of the original inputs.
- README_ancestral_outputs.md and verification_manifest.json: interpretation,
  provenance and verification information.

These archived results preserve the values reported in the manuscript.
The probabilities are marginal nucleotide-state probabilities, not joint
probabilities for codons or amino acid substitutions.

The archive does not include the full H3N2_67_ASR.state file. To rerun the
annotation exporter, generate that file using the alignment and ancestral-state
command documented below. The archived tables provide the probabilities
underlying the seven reported branch changes.

The original inference commands below are retained as recorded. In particular,
the ancestral-state command did not specify an explicit random seed; the
maximum-likelihood seed must not be attributed to that command.


## Verified alignment reconstruction

Software: MAFFT v7.526.

```bash
mafft --auto --thread 1 HA_67_sequences_CDS_1701nt.fasta > HA_67_aligned.fasta
```

This command was verified on the retained study input during revision. Its output contains 67 sequences, 1,701 alignment columns and no gaps. Sequence identifiers, sequence order and aligned nucleotide content match the original input used for IQ-TREE. The reconstructed file is also byte-for-byte identical to the original alignment.

SHA256 of `HA_67_sequences_CDS_1701nt.fasta`:

```text
bc36a9edc1a10367485a87a9a85fe64e2e036a470d527fd0186fbfd80e90a913
```

SHA256 of both the original and reconstructed `HA_67_aligned.fasta`:

```text
787fc2fafb04d911dc0aafc30d13a2a8499fa1257b80f28b2db833b2bf4fea90
```

These hashes identify the exact study files. A separately exported FASTA can have a different file hash because of header, case or line-wrapping differences. Such differences must be distinguished from changes in nucleotide content or sequence order. This verified reconstruction must not be represented as a recovered historical MAFFT command.

## Original maximum likelihood inference

Software: IQ-TREE v3.1.2, executable `iqtree3`.

Source execution record: `H3N2_67.log`.

```bash
iqtree3 -s HA_67_aligned.fasta -st DNA -m MFP -B 1000 -bnni -alrt 1000 -T AUTO -seed 20261026 --prefix H3N2_67
```

ModelFinder selected HKY+F+I under the Bayesian information criterion, as reported in `H3N2_67.iqtree`. Branch support was evaluated with 1,000 ultrafast bootstrap replicates with bootstrap-tree nearest-neighbor interchange refinement and 1,000 SH-aLRT replicates.

The resulting `H3N2_67.treefile` is an unrooted maximum-likelihood tree. Internal support labels are ordered as SH-aLRT / ultrafast bootstrap. The original ML command does not contain `-keep-ident`; IQ-TREE's default handling of identical sequences therefore applies. The execution log records its temporary reduction and subsequent reinsertion of seven sequences.

The values recorded for the three principal subclade groupings are:

| Subclade | Tunisian sequences | International sequences | SH-aLRT | Ultrafast bootstrap |
|---|---:|---:|---:|---:|
| K | 37 | 18 | 92.2 | 96 |
| J.2.2 | 1 | 4 | 95.2 | 98 |
| J.2.4.2 | 1 | 4 | 77.3 | 77 |

These are the values in the original study output, not new estimates generated by the annotation exporter.

## Original ancestral state reconstruction

Source execution record: `H3N2_67_ASR.log`.

```bash
iqtree3 -s HA_67_aligned.fasta -te H3N2_67.treefile -m HKY+F+I -asr -keep-ident -T 2 --prefix H3N2_67_ASR
```

This command fixes the previously inferred topology and reconstructs nucleotide states by IQ-TREE's empirical Bayesian method under HKY+F+I. Identical sequences are retained. No explicit random seed was specified in this command; the seed used for maximum-likelihood inference must not be attributed to the ancestral-state command.

Required outputs for the following step are:

- `H3N2_67_ASR.treefile`, whose internal node names identify the reconstructed states;
- `H3N2_67_ASR.state`, containing the most likely nucleotide state and the marginal posterior probabilities p_A, p_C, p_G and p_T at each alignment position;
- `H3N2_67.treefile`, which supplies the original branch-support values.

## Export branch annotations and nucleotide probabilities

Run the verified revision exporter:

```bash
python3 scripts/08_export_ancestral_HA_annotations.py \
  --tree H3N2_67_ASR.treefile \
  --states H3N2_67_ASR.state \
  --nextclade results/nextclade_HA.tsv \
  --support-tree H3N2_67.treefile \
  --outdir results/asr_annotations
```

Python 3 standard library only is required. The exporter does not rerun phylogenetic inference or ancestral-state reconstruction.

The exporter identifies the branches leading to K, J.2.2 and J.2.4.2 from their descendant accession sets. It checks that the two vaccine reference viruses lie outside each annotated group. It also verifies correspondence between the ASR and ML tree topologies when the support tree is supplied. Branch identification does not depend on hard-coded internal node numbers.

The most likely reconstructed nucleotide sequences are translated in the HA coding frame. For this alignment, the signal peptide comprises amino acids 1-16, HA1 comprises amino acids 17-345, and HA2 comprises amino acids 346-566; the final codon is the terminal stop. Separate residue numbering is then used within each region. All amino acid differences between the reconstructed nodes flanking the three selected branches are exported. No additional posterior-probability cutoff is imposed by the exporter.

Expected outputs for the original study files are:

- `HA_ancestral_branch_changes.tsv`: seven amino acid changes, with flanking nodes, codons, coding positions, nucleotide-state probabilities and branch supports;
- `HA_ancestral_nucleotide_probabilities.tsv`: 42 nucleotide-state records, corresponding to three codon positions at both flanking nodes for each of the seven changes;
- `Substitutions_branches_iTOL.txt`: an iTOL text dataset containing the three branch annotations;
- `ancestral_annotation_summary.json`: subclade counts, inferred changes, iTOL anchors and SHA256 hashes of the input files.

The seven changes recovered from the original outputs are:

| Branch leading to | Amino acid differences |
|---|---|
| K | HA1:K2N, HA1:Q173R, HA2:S49N |
| J.2.2 | HA1:T65K, HA1:S124N, HA2:V18M |
| J.2.4.2 | HA1:F79V |

The nucleotide probabilities underlying these annotations are reported in manuscript Supplementary Table S6. They are marginal probabilities for individual nucleotide states, conditional on the fitted model and fixed topology. They are not joint probabilities for codons, whole amino acid substitutions or root placement. Values of 1.00000 reflect the numerical precision of the original output.

## Figure orientation and iTOL annotation

For the manuscript figure, the tree was displayed rooted on the branch separating A/Croatia/10136RV/2023 (EPI_ISL_19296516) and A/District of Columbia/27/2023 (EPI_ISL_18937823) from the remaining sequences. Both references were assigned to J.2 by Nextclade. This is a display convention, not a root estimated by the reversible substitution model.

Upload the original ML tree to iTOL, apply this displayed rooting, and then import `results/asr_annotations/Substitutions_branches_iTOL.txt`. The text dataset identifies each target node using a pair of descendant tips with that node as their last common ancestor. This identification must be used with a root outside the annotated subclades, as in Figure 3.

The exporter reproduces the annotation text and its target branches. Final text positioning, label colours, the subclade strip, local-sequencing markers, the accession column and other layout choices remain figure-assembly steps in iTOL or the exported graphic; this exporter does not reproduce the complete publication layout automatically.

The manuscript figure displays ultrafast bootstrap values of at least 95, plus the value of 77 for the J.2.4.2 group. The original ML Newick file contains both support measures. When selecting a component of a combined support label for display, the ultrafast bootstrap value is the second component.

## Interpretation and reproduction boundaries

Branch-change direction follows the displayed rooting. The ancestral annotations compare reconstructed internal nodes, whereas scripts 02, 06 and 07 describe observed substitutions relative to A/Darwin/6/2021 in the 37 Tunisian K sequences. These comparisons must not be combined or interpreted as measuring the same set of changes. In particular, HA2:S49N on the reconstructed K branch is compatible with no position-49 change in the Darwin-relative frequency table because the Darwin reference already has HA2:N49.

The original ancestral-state report flags numerous near-zero internal branches. Neither these branch annotations nor the selected HA phylogeny alone establishes transmission routes, geographical origins or the number of introductions into Tunisia.

This document records the original inference commands, a verified route to the original alignment from the final curated coding sequences, and the tested export of branch annotations. It does not provide an executable reconstruction of the original GISAID candidate-pool selection, the surveillance analysis, or every manual figure-layout operation.
