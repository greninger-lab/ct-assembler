#!/usr/bin/env python3
"""Test panel ambiguity and detection, then run real-panel Docker integration fixtures."""

import argparse
from contextlib import contextmanager
import csv
import gzip
import importlib.util
import io
import json
import os
from pathlib import Path
import random
import subprocess
import tempfile
from types import SimpleNamespace
from unittest.mock import patch

PIPELINE = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('plasmid_tools', PIPELINE / 'bin/plasmids.py')
plasmids = importlib.util.module_from_spec(spec)
spec.loader.exec_module(plasmids)


@contextmanager
def directory(path):
    previous = Path.cwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(previous)


def unit_tests():
    with tempfile.TemporaryDirectory() as tmp, directory(tmp):
        Path('panel.fa').write_text('>A\n' + 'A' * 200 + '\n>D\n' + 'A' * 200 + '\n')
        Path('chromosome.fa').write_text('>chromosome\n' + 'C' * 300 + '\n')
        # Ambiguous reads support both panel members; multiple alignments on A are not counted twice.
        sam = '\n'.join([
            'read1\t0\tA\t1\t0\t100M\t*\t0\t0\t*\t*\tAS:i:0',
            'read1\t256\tA\t2\t0\t100M\t*\t0\t0\t*\t*\tAS:i:-6',
            'read1\t256\tD\t1\t0\t100M\t*\t0\t0\t*\t*\tAS:i:0',
        ]) + '\n'
        with patch('sys.stdin', io.StringIO(sam)):
            plasmids.select(SimpleNamespace(panel='panel.fa', chromosome='chromosome.fa', sample='ambiguous'))
        selection = json.loads(Path('ambiguous.selection.json').read_text())
        assert selection['tied_candidates'] == ['A', 'D']
        assert selection['aligned_reads'] == 1
        with patch('sys.stdin', io.StringIO(sam.replace('D\t1', 'D__circular_rotated\t1'))):
            plasmids.select(SimpleNamespace(panel='panel.fa', chromosome='chromosome.fa', sample='circular_ambiguous'))
        assert json.loads(Path('circular_ambiguous.selection.json').read_text())['tied_candidates'] == ['A','D']
        Path('consensus.fa').write_text('>chromosome\n' + 'N' * 300 + '\n>plasmid_A\n' + 'A' * 200 + '\n')
        for label, covered, mapped, expected in [
            ('negative', 0, 0, 'not_detected'),
            ('local_hit', 20, 100, 'insufficient_evidence'),
            ('positive', 200, 100, 'detected'),
        ]:
            Path('depth.tsv').write_text(''.join(f'plasmid_A\t{i}\t{10 if i <= covered else 0}\n' for i in range(1, 201)))
            Path('reads.txt').write_text(str(mapped))
            plasmids.report(SimpleNamespace(sample=label, selection='ambiguous.selection.json',
                consensus='consensus.fa', depth='depth.tsv', mapped_reads='reads.txt',
                min_depth=5, min_reads=20, min_breadth=0.9))
            with Path(f'{label}.plasmid.tsv').open() as handle:
                row = next(csv.DictReader(handle, delimiter='\t'))
            assert row['detection'] == expected, row
    print('PASS: ambiguous alignments retained, duplicate alignments excluded, broad coverage required')


def integration(root, reuse=False):
    root.mkdir(parents=True, exist_ok=True)
    panel = plasmids.fasta_records(PIPELINE / 'assets/reference/ct_plasmids_ncbi_unique.fasta')
    cases = [('positive_standard', 'NC_001372.1', True), ('positive_deletion', 'NC_012630.1', False),
             ('negative', None, True), ('partial', 'NC_001372.1', True), ('junction_only', 'NC_001372.1', True)]
    if not reuse:
        rng = random.Random(123)
        chromosome = ''.join(rng.choices('ACGT', k=4000))
        (root / 'chromosome.fasta').write_text('>chromosome\n' + chromosome + '\n')
        rows = []
        for sample, reference, paired in cases:
            sequence = panel[reference] if reference else chromosome
            paths = [root / f'{sample}_{mate}.fastq.gz' for mate in range(1, 3 if paired else 2)]
            handles = [gzip.open(path, 'wt') for path in paths]
            try:
                for n in range(800):
                    start = rng.randrange(1000, 1150) if sample == 'partial' else rng.randrange(len(sequence)-100,len(sequence)-20) if sample=='junction_only' else rng.randrange(len(sequence))
                    fragment = (sequence * 2)[start:start + 300]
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
            'nextflow', 'run', str(PIPELINE), '--input', 'samplesheet.csv', '--fasta', 'chromosome.fasta', '--assembly_method', 'reference',
            '--outdir', 'results', '--skip_trimming', '--max_reads', '80', '--max_cpus', '2',
            '--max_memory', '4.GB', '-profile', 'docker', '-ansi-log', 'false', '-resume',
            '--annotation_enabled', 'false', '--plasmid_mlst_enabled', 'false', '--skip_host_removal', '--skip_taxon_extraction', '--ompa_typing_enabled', 'false', '--mlst_enabled', 'false', '--ct_typing_enabled', 'false',
        ], cwd=root, check=True)
    # A localized hit may choose a different, equally compatible panel member
    # whose origin lies elsewhere. Fix the reference for the focused cut test.
    (root/'junction_panel.fasta').write_text('>NC_001372.1\n'+panel['NC_001372.1']+'\n')
    original=panel['NC_001372.1']
    replacement=next(base for base in 'ACGT' if base!=original[0])
    junction_sequence=replacement+original[1:20]+'TTG'+original[20:]
    rng=random.Random(777)
    handles=[gzip.open(root/f'junction_variants_{mate}.fastq.gz','wt') for mate in [1,2]]
    try:
        for n in range(800):
            start=rng.randrange(len(junction_sequence)-100,len(junction_sequence)-20)
            fragment=(junction_sequence*2)[start:start+300]
            reads=[fragment[:150],fragment[-150:].translate(str.maketrans('ACGT','TGCA'))[::-1]]
            for mate,(handle,read) in enumerate(zip(handles,reads),1):
                handle.write(f'@junction_variant_{n}/{mate}\n{read}\n+\n'+'I'*len(read)+'\n')
    finally:
        for handle in handles:handle.close()
    with (root/'junction.samples.csv').open('w',newline='') as handle:
        writer=csv.writer(handle)
        writer.writerow(['sample','fastq_1','fastq_2'])
        writer.writerow(['junction_only','junction_variants_1.fastq.gz','junction_variants_2.fastq.gz'])
    subprocess.run([
        'nextflow','run',str(PIPELINE),'--input','junction.samples.csv','--fasta','chromosome.fasta',
        '--plasmid_panel','junction_panel.fasta','--assembly_method','reference','--outdir','junction_results',
        '--skip_trimming','--max_reads','80','--max_cpus','2','--max_memory','4.GB',
        '-profile','docker','-ansi-log','false','-resume','--annotation_enabled','false',
        '--plasmid_mlst_enabled','false','--skip_host_removal','--skip_taxon_extraction','--ompa_typing_enabled','false','--mlst_enabled','false','--ct_typing_enabled','false'],cwd=root,check=True)
    for sample, reference, paired in cases:
        output=root/('junction_results' if sample=='junction_only' else 'results')
        with (output / f'plasmid/{sample}.plasmid.tsv').open() as handle:
            row = next(csv.DictReader(handle, delimiter='\t'))
        consensus = plasmids.fasta_records(output / f'plasmid/{sample}.plasmid.consensus.fa')
        assert len(consensus) == 1, 'Plasmid consensus contains chromosome decoy records'
        sequence = next(iter(consensus.values()))
        if sample.startswith('positive'):
            assert row['detection'] == 'detected', row
            assert row['reference_candidate'] == reference, row
            assert sequence[500:-500] == panel[reference][500:-500], sample
            assert int(row['mapped_reads']) > 80, 'Chromosome read cap reduced plasmid evidence'
            assert int(row['circular_junction_reads']) > 0, 'Circular-junction reads were not recovered'
            assert row['identification_status'] in ['DISTINGUISHED_AT_ASSESSED_SITES','AMBIGUOUS_WITHIN_PANEL','CLOSEST_PANEL_REFERENCE'],row
        elif sample == 'negative':
            assert row['detection'] == 'not_detected', row
            assert set(sequence) == {'N'}, 'Negative sample emitted an unmasked reference plasmid'
        else:
            assert row['detection'] == 'insufficient_evidence', row
            if sample=='junction_only':
                assert int(row['circular_junction_reads']) >= 20,row
                assert sequence[:40]==junction_sequence[:40], 'Origin SNP/insertion was not recovered by real GATK'
                assert len(sequence)==len(panel[reference])+3, 'Junction insertion length was lost'
                assert sequence[-20:]==panel[reference][-20:], 'Tail consensus remained masked despite junction evidence'
                assert 'N' in sequence[500:-500], 'Uncovered plasmid sequence was filled from reference'
        print(sample, row['detection'], row['reference_candidate'], row['breadth_1x'])
    print(f'PASS: nonredundant NCBI panel, standard/deletion references, negative and partial evidence. Outputs: {root}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--unit-only', action='store_true')
    parser.add_argument('--workdir', type=Path)
    parser.add_argument('--reuse',action='store_true',help='Reuse completed main fixtures; run the focused junction fixture and verify outputs')
    args = parser.parse_args()
    if args.reuse and not args.workdir:parser.error('--reuse requires --workdir')
    unit_tests()
    if not args.unit_only:
        root = (args.workdir or Path(tempfile.mkdtemp(prefix='ct-plasmid-test-'))).resolve()
        integration(root,args.reuse)


if __name__ == '__main__':
    main()
