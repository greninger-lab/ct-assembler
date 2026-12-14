#!/usr/bin/env python3
"""Prepare assembly-only read copies with optional Lighter correction and FLASH merging.

Original trimmed reads continue to drive read mapping, variant calls and mixed
infection screening. This helper never writes to its input files.
"""
import argparse
import gzip
import hashlib
from itertools import zip_longest
import json
from pathlib import Path
import shutil
import subprocess


def records(path):
    opener = gzip.open if Path(path).suffix == '.gz' else open
    with opener(path, 'rt') as handle:
        while True:
            header = handle.readline()
            if not header:
                return
            sequence, plus, quality = handle.readline(), handle.readline(), handle.readline()
            if not header.startswith('@') or not plus.startswith('+') or not sequence.strip() or len(sequence.rstrip()) != len(quality.rstrip()):
                raise ValueError('Invalid or truncated FASTQ: ' + str(path))
            name = header[1:].split()[0]
            if name.endswith(('/1', '/2')):
                name = name[:-2]
            yield name, len(sequence.rstrip())


def stats(paths):
    counts = [0] * len(paths)
    bases = [0] * len(paths)
    identities = [hashlib.sha256() for _ in paths]
    xor, total = 0, 0
    for row in zip_longest(*(records(path) for path in paths)):
        if any(record is None for record in row):
            raise ValueError('Unbalanced paired FASTQs')
        if len(row) == 2 and row[0][0] != row[1][0]:
            raise ValueError('Paired FASTQ identifiers are out of sync')
        for index, (name, size) in enumerate(row):
            counts[index] += 1
            bases[index] += size
            identities[index].update((name + '\n').encode())
        value = int.from_bytes(hashlib.sha256(row[0][0].encode()).digest()[:16], 'big')
        xor ^= value
        total = (total + value) % (1 << 128)
    return dict(counts=counts, bases=bases, ordered_ids=[digest.hexdigest() for digest in identities],
                ids_xor=xor, ids_sum=total)


def copy_gzip(source, destination):
    if Path(source).resolve() == Path(destination).resolve():
        raise ValueError('Assembly preprocessing cannot replace an input FASTQ')
    if Path(source).suffix == '.gz':
        shutil.copyfile(source, destination)
    else:
        with open(source, 'rb') as raw, gzip.open(destination, 'wb') as zipped:
            shutil.copyfileobj(raw, zipped)


def preprocess(args):
    if len(args.reads) not in [1, 2] or args.genome_size < 1 or args.threads < 1:
        raise ValueError('Supply one single-end FASTQ or two paired FASTQs and positive resources')
    if args.merge_min_overlap < 1 or args.merge_max_overlap < args.merge_min_overlap or not 0 <= args.merge_max_mismatch <= 0.25:
        raise ValueError('Invalid merge parameters')
    reads = [Path(path) for path in args.reads]
    original = stats(reads)
    if not original['counts'][0]:
        raise ValueError('No reads available for assembly')
    sources = [Path(f'R{index}.fq.gz') for index in range(1, len(reads) + 1)]
    for source, destination in zip(reads, sources):
        copy_gzip(source, destination)
    commands = []
    with Path(f'{args.sample}.assembly_preprocess.log').open('w') as log:
        def run(command):
            commands.append(command)
            log.write('COMMAND: ' + json.dumps(command) + '\n')
            log.flush()
            subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
        if args.correction:
            command = ['lighter', '-od', '.', '-K', '32', str(args.genome_size),
                       '-t', str(args.threads), '-maxcor', '1']
            for source in sources:
                command += ['-r', str(source)]
            run(command)
            sources = [Path(f'R{index}.cor.fq.gz') for index in range(1, len(reads) + 1)]
            corrected = stats(sources)
            if corrected['counts'] != original['counts'] or corrected['ordered_ids'] != original['ordered_ids']:
                raise ValueError('Read correction changed read count, order or identifiers')
        else:
            corrected = original
        merged_pairs, unmerged_pairs = 0, corrected['counts'][0] if len(reads) == 2 else 0
        if args.merging and len(reads) == 2:
            run(['flash', '-m', str(args.merge_min_overlap), '-M', str(args.merge_max_overlap),
                 '-x', str(args.merge_max_mismatch), '-z', '-t', str(args.threads),
                 '-d', '.', '-o', 'flash', *map(str, sources)])
            unmerged = [Path('flash.notCombined_1.fastq.gz'), Path('flash.notCombined_2.fastq.gz')]
            merged = Path('flash.extendedFrags.fastq.gz')
            unmerged_stats, merged_stats = stats(unmerged), stats([merged])
            merged_pairs, unmerged_pairs = merged_stats['counts'][0], unmerged_stats['counts'][0]
            if merged_pairs + unmerged_pairs != original['counts'][0] or (
                    unmerged_stats['ids_xor'] ^ merged_stats['ids_xor']) != original['ids_xor'] or (
                    unmerged_stats['ids_sum'] + merged_stats['ids_sum']) % (1 << 128) != original['ids_sum']:
                raise ValueError('FLASH outputs do not preserve the original read-pair identities')
            for index, source in enumerate(unmerged, 1):
                shutil.copyfile(source, f'assembly_{index}.fastq.gz')
            shutil.copyfile(merged, 'assembly_merged.fastq.gz')
            layout = 'merged_only' if unmerged_pairs == 0 else 'paired_merged' if merged_pairs else 'paired'
        else:
            for index, source in enumerate(sources, 1):
                shutil.copyfile(source, f'assembly_{index}.fastq.gz')
            layout = 'single' if len(reads) == 1 else 'paired'
    metadata = dict(sample=args.sample,
        assembly_read_correction='LIGHTER' if args.correction else 'DISABLED',
        assembly_read_merging='FLASH' if args.merging and len(reads) == 2 else 'SKIPPED_SINGLE_END' if args.merging else 'DISABLED',
        assembly_input_read_pairs=original['counts'][0] if len(reads) == 2 else 0,
        assembly_input_reads=sum(original['counts']), assembly_input_bases=sum(original['bases']),
        assembly_merged_pairs=merged_pairs, assembly_unmerged_pairs=unmerged_pairs,
        assembly_layout=layout, assembly_genome_size=args.genome_size,
        merge_min_overlap=args.merge_min_overlap, merge_max_overlap=args.merge_max_overlap,
        merge_max_mismatch=args.merge_max_mismatch, commands=commands,
        original_read_usage='Unmodified original trimmed reads remain the mapping and variant-calling inputs')
    Path(f'{args.sample}.assembly_preprocess.json').write_text(json.dumps(metadata, indent=2) + '\n')
    return layout


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sample', required=True)
    parser.add_argument('--reads', nargs='+', required=True)
    parser.add_argument('--correction', action='store_true')
    parser.add_argument('--merging', action='store_true')
    parser.add_argument('--genome-size', type=int, default=1040000)
    parser.add_argument('--threads', type=int, default=4)
    parser.add_argument('--merge-min-overlap', type=int, default=20)
    parser.add_argument('--merge-max-overlap', type=int, default=300)
    parser.add_argument('--merge-max-mismatch', type=float, default=0.1)
    args = parser.parse_args()
    print(preprocess(args))


if __name__ == '__main__':
    main()
