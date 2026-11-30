#!/usr/bin/env python3
r"""Export H3 HA branch annotations from existing IQ-TREE ancestral states.

This exporter was prepared during manuscript revision to document the processing
of the existing outputs; it is not claimed to be the original historical code.
It does not infer a phylogeny, run ancestral-state reconstruction, or compare
tip sequences against A/Darwin/6/2021. Python 3 standard library only.

Example, from the repository root:
  python3 scripts/08_export_ancestral_HA_annotations.py \
    --tree H3N2_67_ASR.treefile --states H3N2_67_ASR.state \
    --nextclade results/nextclade_HA.tsv --support-tree H3N2_67.treefile \
    --outdir results/asr_annotations

Coordinates apply to the study's 1,701-nt HA coding alignment: signal peptide
aa 1-16, HA1 aa 17-345, HA2 aa 346-566, followed by the terminal stop codon.
The input tree must have IQ-TREE internal node names matching the .state file.
"""

import argparse
import csv
import hashlib
import itertools
import json
import math
import re
from pathlib import Path

ACCESSION = re.compile(r'EPI_ISL_\d+')
REGIONS = [('SigPep', 0, 16), ('HA1', 16, 345), ('HA2', 345, 566)]
CODE = dict(zip((''.join(c) for c in itertools.product('TCAG', repeat=3)),
                'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))


def parse_tree(path):
    text = path.read_text().strip()
    pos = 0
    nodes = {}

    def token():
        nonlocal pos
        start = pos
        while pos < len(text) and text[pos] not in '(),:;':
            pos += 1
        return text[start:pos].strip()

    def subtree(parent=None):
        nonlocal pos
        i = len(nodes)
        node = {'name': '', 'parent': parent, 'children': []}
        nodes[i] = node
        if text[pos] == '(':
            pos += 1
            while True:
                node['children'].append(subtree(i))
                if text[pos] == ')':
                    pos += 1
                    break
                if text[pos] != ',':
                    raise ValueError('Unexpected Newick separator.')
                pos += 1
        node['name'] = token()
        if pos < len(text) and text[pos] == ':':
            pos += 1
            token()
        return i

    subtree()
    if text[pos:] != ';':
        raise ValueError('Expected a single Newick tree ending in a semicolon.')
    adjacency = {i: [] for i in nodes}
    leaves = {}
    for i, node in nodes.items():
        if node['parent'] is not None:
            adjacency[i].append(node['parent'])
            adjacency[node['parent']].append(i)
        if not node['children']:
            matches = ACCESSION.findall(node['name'])
            if len(matches) != 1:
                raise ValueError('Each tip must contain one EPI_ISL accession.')
            leaves[i] = matches[0]
    if len(leaves) != len(set(leaves.values())):
        raise ValueError('Repeated tip accessions require curation.')
    return nodes, adjacency, leaves


def component(start, blocked, adjacency, leaves):
    result = set()
    stack = [(start, blocked)]
    while stack:
        current, parent = stack.pop()
        if current in leaves:
            result.add(leaves[current])
        stack.extend((child, current) for child in adjacency[current] if child != parent)
    return result


def group_edge(target, adjacency, leaves):
    matches = [(a, b) for a in adjacency for b in adjacency[a]
               if component(b, a, adjacency, leaves) == target]
    if len(matches) != 1:
        raise ValueError('The target subclade must define one unambiguous tree split.')
    return matches[0]


def splits(adjacency, leaves):
    all_tips = set(leaves.values())
    output = set()
    for a in adjacency:
        for b in adjacency[a]:
            if a >= b:
                continue
            side = component(a, b, adjacency, leaves)
            other = all_tips - side
            if min(len(side), len(other)) >= 2:
                output.add(min(tuple(sorted(side)), tuple(sorted(other))))
    return output


def write_tsv(path, fields, rows):
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--tree', type=Path, required=True, help='Named IQ-TREE ASR tree.')
    parser.add_argument('--states', type=Path, required=True, help='Matching IQ-TREE .state file.')
    parser.add_argument('--nextclade', type=Path, required=True, help='Curated Nextclade TSV.')
    parser.add_argument('--support-tree', type=Path, help='Original ML tree with SH-aLRT/UFBoot labels.')
    parser.add_argument('--outdir', type=Path, default=Path('results/asr_annotations'))
    parser.add_argument('--subclades', nargs='+', default=['K', 'J.2.2', 'J.2.4.2'])
    parser.add_argument('--expected-tips', type=int, default=67)
    args = parser.parse_args()

    nodes, adjacency, leaves = parse_tree(args.tree)
    if len(leaves) != args.expected_tips:
        raise ValueError('Unexpected number of tree tips; verify the input dataset.')
    accessions = set(leaves.values())
    names = {accession: nodes[i]['name'] for i, accession in leaves.items()}
    references = {'EPI_ISL_19296516', 'EPI_ISL_18937823'}
    if not references <= accessions:
        raise ValueError('The two vaccine references used for display orientation are required.')

    assignments = {}
    with args.nextclade.open(encoding='utf-8-sig', newline='') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            matches = set(ACCESSION.findall(row['seqName'])) & accessions
            if not matches:
                continue
            if len(matches) != 1:
                raise ValueError('Ambiguous Nextclade sequence identifier.')
            accession = matches.pop()
            if accession in assignments:
                raise ValueError('Repeated Nextclade record for a tree accession.')
            assignments[accession] = row['clade']
    if set(assignments) != accessions:
        raise ValueError('Nextclade assignments are missing for some tree tips.')

    groups = {clade: {a for a, c in assignments.items() if c == clade}
              for clade in args.subclades}
    edges = {}
    for clade, target in groups.items():
        if len(target) < 2 or references & target:
            raise ValueError('Each annotated subclade must contain at least two non-reference tips.')
        outside, inside = group_edge(target, adjacency, leaves)
        if not references <= component(outside, inside, adjacency, leaves):
            raise ValueError('Target-branch direction conflicts with the display-root convention.')
        edges[clade] = (outside, inside)
    wanted_nodes = {nodes[i]['name'] for edge in edges.values() for i in edge}
    if len(wanted_nodes) != len({i for edge in edges.values() for i in edge}):
        raise ValueError('Reconstructed internal node names must be unique.')

    states = {n: {} for n in wanted_nodes}
    with args.states.open() as handle:
        reader = csv.DictReader((line for line in handle if not line.startswith('#')), delimiter='\t')
        for row in reader:
            if row['Node'] not in states:
                continue
            site = int(row['Site'])
            if site in states[row['Node']]:
                raise ValueError('Repeated node/site state.')
            if row['State'] not in 'ACGT' or len(row['State']) != 1:
                raise ValueError('Ambiguous reconstructed state requires separate review.')
            probs = {base: float(row['p_' + base]) for base in 'ACGT'}
            if (any(not math.isfinite(p) or not 0 <= p <= 1 for p in probs.values())
                    or abs(sum(probs.values()) - 1) > 0.0001
                    or probs[row['State']] < max(probs.values())):
                raise ValueError('Invalid nucleotide-state probabilities or state assignment.')
            states[row['Node']][site] = row
    if any(set(s) != set(range(1, 1702)) for s in states.values()):
        raise ValueError('Expected complete 1,701-nt ancestral coding sequences.')
    sequences = {n: ''.join(s[i]['State'] for i in range(1, 1702)) for n, s in states.items()}
    proteins = {n: ''.join(CODE[s[i:i+3]] for i in range(0, 1701, 3))
                for n, s in sequences.items()}
    if any('*' in p[:-1] or p[-1] != '*' for p in proteins.values()):
        raise ValueError('Check the coding frame and reconstructed stop codons.')

    support = {}
    if args.support_tree:
        sn, sa, sl = parse_tree(args.support_tree)
        if set(sl.values()) != accessions or splits(sa, sl) != splits(adjacency, leaves):
            raise ValueError('The support tree and ASR tree must have the same topology and tips.')
        for clade, target in groups.items():
            a, b = group_edge(target, sa, sl)
            label = sn[b]['name'] if sn[b]['parent'] == a else sn[a]['name']
            values = label.split('/')
            if len(values) != 2:
                raise ValueError('Expected SH-aLRT/UFBoot labels in the support tree.')
            support[clade] = {'SH_aLRT': float(values[0]), 'UFBoot': float(values[1])}

    changes, nucleotide_rows, summaries, itol_rows = [], [], {}, []
    for clade, (outside, inside) in edges.items():
        parent, child = nodes[outside]['name'], nodes[inside]['name']
        branch_changes = []
        for region, start, end in REGIONS:
            for position, (before, after) in enumerate(
                    zip(proteins[parent][start:end], proteins[child][start:end]), 1):
                if before == after:
                    continue
                first = 3 * (start + position - 1) + 1
                sites = list(range(first, first + 3))
                label = f'{region}:{before}{position}{after}'
                item = {'Subclade': clade, 'Parent_node': parent, 'Child_node': child,
                        'Amino_acid_change': label, 'Region': region, 'Residue_position': position,
                        'HA_coding_positions': ','.join(map(str, sites)),
                        'Parent_codon': sequences[parent][first-1:first+2],
                        'Child_codon': sequences[child][first-1:first+2]}
                for role, node in [('Parent', parent), ('Child', child)]:
                    item[role + '_nucleotide_state_probabilities'] = ','.join(
                        states[node][i]['p_' + states[node][i]['State']] for i in sites)
                    for i in sites:
                        row = states[node][i]
                        nucleotide_rows.append({
                            'Subclade': clade, 'Amino_acid_change': label, 'Node_role': role,
                            'Node': node, 'HA_coding_position': i, 'State': row['State'],
                            **{key: row[key] for key in ['p_A', 'p_C', 'p_G', 'p_T']},
                        })
                item.update(support.get(clade, {}))
                changes.append(item)
                branch_changes.append(label)
        child_sides = [component(n, inside, adjacency, leaves)
                       for n in adjacency[inside] if n != outside]
        if len(child_sides) < 2:
            raise ValueError('Cannot choose two descendant anchors for the clade node.')
        anchors = [min(side, key=lambda a: names[a]) for side in child_sides[:2]]
        text_parts = []
        for region, _, _ in REGIONS:
            values = [x.split(':', 1)[1] for x in branch_changes if x.startswith(region + ':')]
            if values:
                text_parts.append(region + ': ' + ', '.join(values))
        annotation = '; '.join(text_parts)
        if annotation:
            itol_rows.append(names[anchors[0]] + '---' + names[anchors[1]] + '\t' + annotation
                             + '\t0.5\t#000000\tnormal\t0.7\t0')
        summaries[clade] = {'parent_node': parent, 'child_node': child,
                            'tips': len(groups[clade]), 'amino_acid_changes': branch_changes,
                            'itol_anchor_accessions': anchors,
                            'itol_annotation': annotation, **support.get(clade, {})}

    args.outdir.mkdir(parents=True, exist_ok=True)
    if not changes:
        raise ValueError('No amino acid differences were inferred on the selected branches.')
    write_tsv(args.outdir / 'HA_ancestral_branch_changes.tsv', list(changes[0]), changes)
    write_tsv(args.outdir / 'HA_ancestral_nucleotide_probabilities.tsv',
              list(nucleotide_rows[0]), nucleotide_rows)
    header = ('DATASET_TEXT\nSEPARATOR TAB\nDATASET_LABEL\tInferred branch substitutions\n'
              'COLOR\t#000000\nLABELS_BELOW\t1\nVERTICAL_SHIFT\t4\nSHOW_LABELS\t0\nDATA\n')
    (args.outdir / 'Substitutions_branches_iTOL.txt').write_text(header + '\n'.join(itol_rows) + '\n')
    inputs = {'asr_tree': args.tree, 'states': args.states, 'nextclade': args.nextclade}
    if args.support_tree:
        inputs['support_tree'] = args.support_tree
    report = {'tip_count': len(leaves), 'coding_alignment_length': 1701,
              'orientation': 'Outside to inside each target clade, with both vaccine references outside.',
              'probabilities': 'Marginal nucleotide-state probabilities, not joint codon or substitution probabilities.',
              'itol_display': 'Apply after rooting the tree outside the annotated clades as in Figure 3; final label placement is manual.',
              'branches': summaries,
              'input_sha256': {k: hashlib.sha256(p.read_bytes()).hexdigest() for k, p in inputs.items()}}
    (args.outdir / 'ancestral_annotation_summary.json').write_text(json.dumps(report, indent=2) + '\n')
    print(f'Exported {len(changes)} amino acid changes and {len(nucleotide_rows)} nucleotide-state records.')
    print(args.outdir)


if __name__ == '__main__':
    main()
