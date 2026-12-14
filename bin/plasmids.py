#!/usr/bin/env python3
"""Score a plasmid reference panel and report coverage after single-reference remapping."""

import argparse
import csv
import json
from pathlib import Path
import re
import sys

ROTATED_SUFFIX = '__circular_rotated'


def screen_panel(args):
    panel = fasta_records(args.panel)
    if any(name.endswith(ROTATED_SUFFIX) for name in panel):
        raise ValueError('Panel identifiers use the reserved circular suffix')
    records = dict(panel)
    for name, sequence in panel.items():
        cut = len(sequence) // 2
        records[name + ROTATED_SUFFIX] = sequence[cut:] + sequence[:cut]
    Path('screen.fasta').write_text(''.join(f'>{name}\n{seq}\n' for name, seq in records.items()))


def fasta_records(path):
    records = {}
    name = None
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            name = line[1:].split()[0]
            if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', name) or name in records:
                raise ValueError(f'Invalid or duplicate reference identifier: {name}')
            records[name] = ''
        elif line.strip():
            if name is None:
                raise ValueError('Sequence encountered before a FASTA header')
            records[name] += line.strip().upper()
    if not records or any(not seq or set(seq) - set('ACGTN') for seq in records.values()):
        raise ValueError('Reference panel must contain nonempty DNA sequences (ACGTN)')
    return records


def select(args):
    panel = fasta_records(args.panel)
    chromosome = fasta_records(args.chromosome)
    scores = {name: {'aligned_reads': 0, 'alignment_score': 0, 'support_score': 0} for name in panel}
    current = None
    best = {}

    def flush():
        for (name, mate), (support, alignment) in best.items():
            scores[name]['aligned_reads'] += 1
            scores[name]['alignment_score'] += alignment
            scores[name]['support_score'] += support

    # All alignments are retained, including secondary alignments to similar panel members.
    # Count each read at most once per reference, using its best alignment on that reference.
    for line in sys.stdin:
        if line.startswith('@'):
            continue
        fields = line.rstrip().split('\t')
        qname, flag, name = fields[0], int(fields[1]), fields[2]
        if name.endswith(ROTATED_SUFFIX):
            name = name[:-len(ROTATED_SUFFIX)]
        if qname != current:
            flush()
            best = {}
            current = qname
        if flag & (4 | 512 | 2048) or name not in panel:
            continue
        tags = dict(tag.split(':', 2)[::2] for tag in fields[11:] if tag.startswith('AS:i:'))
        if 'AS' not in tags:
            raise ValueError('Panel alignment is missing its Bowtie2 AS tag')
        alignment = int(tags['AS'])
        read_length = sum(int(n) for n, op in re.findall(r'(\d+)([MIDNSHP=X])', fields[5]) if op in 'MIS=X')
        support = max(0, read_length + alignment)
        key = (name, 1 if flag & 64 else 2 if flag & 128 else 0)
        best[key] = max(best.get(key, (-1, -10**9)), (support, alignment))
    flush()
    ranked = sorted(panel, key=lambda name: (-scores[name]['support_score'], -scores[name]['aligned_reads'], name))
    selected = ranked[0]
    tied = [name for name in ranked if (scores[name]['support_score'], scores[name]['aligned_reads']) ==
            (scores[selected]['support_score'], scores[selected]['aligned_reads'])]
    contig = 'plasmid_' + selected
    if contig in chromosome:
        raise ValueError(f'Chromosome reference already contains the selected plasmid identifier: {contig}')
    combined = dict(chromosome)
    combined[contig] = panel[selected]
    Path('reference.fasta').write_text(''.join(f'>{name}\n{seq}\n' for name, seq in combined.items()))
    rotation = len(panel[selected]) // 2
    rotated = dict(chromosome)
    rotated[contig] = panel[selected][rotation:] + panel[selected][:rotation]
    Path('reference.rotated.fasta').write_text(''.join(f'>{name}\n{seq}\n' for name, seq in rotated.items()))
    Path('selected.bed').write_text(f'{contig}\t0\t{len(panel[selected])}\n')
    Path('selected.rotated.bed').write_text(f'{contig}\t0\t{len(panel[selected])}\n')
    Path('candidate_target.fasta').write_text(f'>{contig}\n{panel[selected] * 2}\n')
    selection = dict(sample=args.sample, selected_reference=selected, contig=contig,
                     length=len(panel[selected]), rotation=rotation, tied_candidates=tied,
                     screen_method='two_linearizations_best_alignment_per_read_per_reference', **scores[selected])
    Path(f'{args.sample}.selection.json').write_text(json.dumps(selection, indent=2) + '\n')
    with Path(f'{args.sample}.screen.tsv').open('w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerow(['sample', 'reference_candidate', 'length', 'aligned_reads', 'alignment_score', 'support_score', 'selected'])
        for name in ranked:
            value = scores[name]
            writer.writerow([args.sample, name, len(panel[name]), value['aligned_reads'], value['alignment_score'], value['support_score'], name == selected])


def report(args):
    selection = json.loads(Path(args.selection).read_text())
    length, contig = selection['length'], selection['contig']
    depths = {}
    for line in Path(args.depth).read_text().splitlines():
        name, pos, depth = line.split('\t')
        if name == contig:
            depths[int(pos)] = int(depth)
    if len(depths) != length:
        raise ValueError(f'Expected depth at all {length} positions of {contig}, found {len(depths)}')
    mapped = int(Path(args.mapped_reads).read_text())
    breadth = sum(depth > 0 for depth in depths.values()) / length
    callable_breadth = sum(depth >= args.min_depth for depth in depths.values()) / length
    detected = mapped >= args.min_reads and breadth >= args.min_breadth
    status = 'detected' if detected else 'insufficient_evidence' if mapped else 'not_detected'
    sequence = fasta_records(args.consensus)[contig]
    with Path(f'{args.sample}.plasmid.tsv').open('w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerow(['sample', 'detection', 'reference_candidate', 'tied_candidates', 'reference_length',
                         'mapped_reads', 'mean_depth', 'breadth_1x', 'breadth_min_depth', 'consensus_non_N_fraction'])
        writer.writerow([args.sample, status, selection['selected_reference'], ';'.join(selection['tied_candidates']),
                         length, mapped, f'{sum(depths.values()) / length:.6f}', f'{breadth:.6f}',
                         f'{callable_breadth:.6f}', f'{(len(sequence) - sequence.count("N")) / len(sequence):.6f}'])
    header = f'{contig} sample={args.sample} detection={status} reference_candidate={selection["selected_reference"]}'
    Path(f'{args.sample}.plasmid.consensus.fa').write_text('>' + header + '\n' +
        '\n'.join(sequence[i:i + 80] for i in range(0, len(sequence), 80)) + '\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    screen = commands.add_parser('screen-panel')
    screen.add_argument('--panel', required=True)
    selection = commands.add_parser('select')
    for name in ['panel', 'chromosome', 'sample']:
        selection.add_argument('--' + name, required=True)
    reporting = commands.add_parser('report')
    for name in ['sample', 'selection', 'consensus', 'depth', 'mapped-reads']:
        reporting.add_argument('--' + name, required=True)
    reporting.add_argument('--min-depth', type=int, required=True)
    reporting.add_argument('--min-reads', type=int, required=True)
    reporting.add_argument('--min-breadth', type=float, required=True)
    args = parser.parse_args()
    {'select': select, 'report': report, 'screen-panel': screen_panel}[args.command](args)


if __name__ == '__main__':
    main()
