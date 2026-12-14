#!/usr/bin/env python3
"""Run a small Docker integration test with synthetic paired, single and unmapped reads."""

import argparse
import csv
import gzip
from pathlib import Path
import random
import subprocess
import tempfile


def read_fasta(path):
    records = {}
    for line in path.read_text().splitlines():
        if line.startswith('>'):
            name = line[1:].split()[0]
            records[name] = ''
        else:
            records[name] += line
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workdir', type=Path, help='Keep fixtures and outputs in this directory')
    args = parser.parse_args()
    root = (args.workdir or Path(tempfile.mkdtemp(prefix='ctassembly-smoke-'))).resolve()
    root.mkdir(parents=True, exist_ok=True)
    pipeline = Path(__file__).resolve().parents[1]
    rng = random.Random(42)
    reference = ''.join(rng.choices('ACGT', k=4000))
    plasmid = ''.join(rng.choices('ACGT', k=800))
    alt = next(base for base in 'ACGT' if base != reference[1500])
    # A SNP, 3-base insertion and 2-base deletion, all well inside covered regions.
    genome = reference[:1500] + alt + reference[1501:1900] + 'GAC' + reference[1900:2200] + reference[2202:]
    (root / 'reference.fasta').write_text(f'>chromosome\n{reference}\n>plasmid\n{plasmid}\n')
    rows = []
    for sample, paired in [('paired', True), ('single', False), ('unmapped', True)]:
        paths = [root / f'{sample}_{mate}.fastq.gz' for mate in range(1, 3 if paired else 2)]
        handles = [gzip.open(path, 'wt') for path in paths]
        try:
            for n in range(600):
                start = rng.randrange(100, 2800)
                fragment = genome[start:start + 300]
                if sample == 'unmapped':
                    fragment = ''.join(rng.choices('ACGT', k=300))
                reads = [fragment[:150]]
                if paired:
                    reads.append(fragment[-150:].translate(str.maketrans('ACGT', 'TGCA'))[::-1])
                for mate, (handle, read) in enumerate(zip(handles, reads), 1):
                    handle.write(f'@{sample}_{n}/{mate}\n{read}\n+\n' + 'I' * len(read) + '\n')
        finally:
            for handle in handles:
                handle.close()
        rows.append([sample, paths[0].name, paths[1].name if paired else ''])
    with (root / 'samplesheet.csv').open('w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['sample', 'fastq_1', 'fastq_2'])
        writer.writerows(rows)
    subprocess.run([
        'nextflow', 'run', str(pipeline), '--input', 'samplesheet.csv',
        '--fasta', 'reference.fasta', '--assembly_method', 'reference', '--outdir', 'results', '--max_reads', '600',
        '--max_cpus', '2', '--max_memory', '4.GB', '--skip_plasmid_detection', '-profile', 'docker', '-ansi-log', 'false', '-resume',
        '--annotation_enabled', 'false', '--skip_host_removal', '--skip_taxon_extraction', '--ompa_typing_enabled', 'false', '--mlst_enabled', 'false', '--ct_typing_enabled', 'false',
    ], cwd=root, check=True)
    for sample in ['paired', 'single', 'unmapped']:
        records = read_fasta(root / f'results/consensus/{sample}.consensus.fa')
        assert records['plasmid'] == 'N' * 800, f'{sample}: uncovered plasmid was not masked'
        if sample == 'unmapped':
            assert records['chromosome'] == 'N' * 4000, 'Unmapped sample was not fully masked'
        else:
            assert len(records['chromosome']) == len(genome), f'{sample}: indel length mismatch'
            assert records['chromosome'][1200:2500] == genome[1200:2500], f'{sample}: SNP/indel mismatch'
            assert records['chromosome'][:100] == 'N' * 100, f'{sample}: uncovered prefix not masked'
        assert (root / f'results/bam/{sample}.final.bam.bai').is_file()
    count = int(subprocess.check_output([
        'samtools', 'view', '-c', str(root / 'results/bam/paired.final.bam')
    ], text=True))
    assert 400 < count < 800, f'Subsampling did not reduce 1200 paired reads to approximately 600: {count}'
    print(f'PASS: SNP, insertion, deletion, masking, paired/single/unmapped reads and subsampling. Outputs: {root}')


if __name__ == '__main__':
    main()
