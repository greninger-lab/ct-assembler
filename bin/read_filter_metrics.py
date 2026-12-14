#!/usr/bin/env python3
"""Validate filtered FASTQ pairs and record read counts (mates counted individually)."""
import argparse
import gzip
import itertools
import json
from pathlib import Path


def records(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as handle:
        while True:
            header = handle.readline()
            if not header:
                return
            sequence, plus, quality = [handle.readline().rstrip('\r\n') for _ in range(3)]
            if not header.startswith('@') or not plus.startswith('+') or not sequence or len(sequence) != len(quality):
                raise ValueError('Malformed FASTQ record: ' + str(path))
            identifier = header[1:].split()[0]
            if identifier.endswith(('/1','/2')):
                identifier = identifier[:-2]
            yield identifier


def count(paths):
    if len(paths) not in [1,2]:
        raise ValueError('Expected one single-end FASTQ or two paired-end FASTQs')
    total = 0
    for identifiers in itertools.zip_longest(*(records(path) for path in paths)):
        if None in identifiers or len(set(identifiers)) != 1:
            raise ValueError('Filtered FASTQs have unsynchronized mates')
        total += len(paths)
    return total


def run(args):
    counts, cache = {}, {}
    for name in ['raw','host','trimmed','target']:
        paths = getattr(args,name)
        key = tuple(str(Path(path).resolve()) for path in paths)
        if key not in cache: cache[key] = count(paths)
        counts[name] = cache[key]
    if not counts['raw'] >= counts['host'] >= counts['trimmed'] >= counts['target']:
        raise ValueError('Filtering increased the number of reads')
    if not args.host_enabled and counts['raw'] != counts['host']:
        raise ValueError('Disabled host filtering changed read count')
    if not args.target_enabled and counts['trimmed'] != counts['target']:
        raise ValueError('Disabled taxon extraction changed read count')
    summary=dict(host_removal_status='COMPLETE' if args.host_enabled else 'DISABLED',
        host_filtered_reads=counts['host'],host_removed_reads=counts['raw']-counts['host'],
        taxon_extraction_status=('NO_TARGET_READS' if not counts['target'] else 'COMPLETE') if args.target_enabled else 'DISABLED',
        taxon_extraction_taxid=args.taxid if args.target_enabled else '',
        taxon_extraction_include_parents=args.include_parents if args.target_enabled else '',
        assembly_input_reads=counts['target'],scrubbed_reads=counts['target'] if args.target_enabled else '')
    data=dict(sample=args.sample,summary=summary,counts=counts,
        host_database=args.host_database if args.host_enabled else '',
        standard_database=args.standard_database if args.target_enabled else '',
        interpretation='Counts are individual reads. Human-only Kraken2 classification removes classified reads and retains unclassified reads. Plasmid and consensus mapping use host-filtered trimmed reads; assembly uses extracted target reads. Taxonomic classification is database-dependent and does not prove organism presence or absence.')
    Path(args.sample+'.read_filter.json').write_text(json.dumps(data,indent=2)+'\n')
    Path('target_count.txt').write_text(str(counts['target']))
    Path('mapping_count.txt').write_text(str(counts['trimmed']))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sample',required=True)
    for name in ['raw','host','trimmed','target']:parser.add_argument('--'+name,nargs='+',required=True)
    for name in ['host-enabled','target-enabled','include-parents']:parser.add_argument('--'+name,action='store_true')
    parser.add_argument('--taxid',type=int,default=813)
    parser.add_argument('--host-database',default='');parser.add_argument('--standard-database',default='')
    run(parser.parse_args())


if __name__=='__main__':main()
