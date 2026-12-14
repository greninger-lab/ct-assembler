#!/usr/bin/env python3
"""Two-reference integration: SPAdes, Mash, minimap2, read remapping and shared-reference variants.

Run with native tools on PATH. --mock-gatk explicitly uses a bcftools stand-in;
it validates integration, not GATK accuracy. A real native GATK can also be used.
"""
import argparse
import csv
import gzip
import importlib.util
import json
import os
from pathlib import Path
from output_paths import published_sample_file
import random
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('hybrid_tools', ROOT / 'bin/hybrid_reference.py')
hybrid = importlib.util.module_from_spec(spec)
spec.loader.exec_module(hybrid)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mock-gatk', action='store_true')
    parser.add_argument('--preprocess', action='store_true', help='Test optional Lighter/FLASH assembly preprocessing')
    parser.add_argument('--merged-only', action='store_true', help='With --preprocess, make the paired library fully mergeable')
    parser.add_argument('--rotated-reference', action='store_true', help='Reverse/rotate sample b reference to test consensus normalization')
    parser.add_argument('--workdir', type=Path)
    args = parser.parse_args()
    if args.merged_only and not args.preprocess:parser.error('--merged-only requires --preprocess')
    work = (args.workdir or Path(tempfile.mkdtemp(prefix='ct-hybrid-smoke-'))).resolve()
    work.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    if args.mock_gatk:
        env['PATH'] = str(ROOT / 'tests/fixtures') + os.pathsep + env['PATH']
    for tool in ['spades.py', 'mash', 'minimap2', 'bowtie2', 'samtools', 'bcftools', 'seqkit', 'gatk', 'nextflow']:
        if not shutil.which(tool, path=env['PATH']):
            raise SystemExit('Missing native tool: ' + tool)
    if args.preprocess:
        for tool in ['lighter','flash']:
            if not shutil.which(tool,path=env['PATH']):raise SystemExit('Missing native tool: '+tool)
    rng = random.Random(813)
    reference = ''.join(rng.choices('ACGT', k=6000))
    alternative = list(reference)
    # Approximately 1% divergence models chromosome differences within Ct.
    for position in range(10, len(reference), 100):
        alternative[position] = rng.choice([base for base in 'ACGT' if base != reference[position]])
    alternative = ''.join(alternative)
    hybrid.write_fasta(work / 'common.fasta', {'NC_000117.1': reference})
    alternate_reference=alternative
    if args.rotated_reference:
        alternate_reference=alternative.translate(hybrid.COMPLEMENT)[::-1]
        alternate_reference=alternate_reference[700:]+alternate_reference[:700]
    hybrid.write_fasta(work / 'panel.fasta', {'NC_000117.1': reference, 'NC_000999.1': alternate_reference})
    cases = []
    for sample, original, paired, accession in [('a', reference, True, 'NC_000117.1'),
                                               ('b', alternative, False, 'NC_000999.1')]:
        alt = next(base for base in 'ACGT' if base != original[1800])
        genome = original[:1800] + alt + original[1801:2600] + 'GAC' + original[2600:3600] + original[3602:]
        paths = [work / f'{sample}_{mate}.fastq.gz' for mate in range(1, 3 if paired else 2)]
        handles = [gzip.open(path, 'wt') for path in paths]
        try:
            for n in range(1800):
                start = rng.randrange(100, len(genome) - 400)
                size = 180 if args.merged_only and paired else 220 if args.preprocess and paired and n % 2 == 0 else 300
                fragment = genome[start:start + size]
                reads = [fragment[:150]]
                if paired:
                    reads.append(fragment[-150:].translate(hybrid.COMPLEMENT)[::-1])
                for mate, (handle, read) in enumerate(zip(handles, reads), 1):
                    handle.write(f'@{sample}_{n}/{mate}\n{read}\n+\n' + 'I' * len(read) + '\n')
        finally:
            for handle in handles:
                handle.close()
        cases.append((sample, accession, genome, paths))
    with (work / 'samples.csv').open('w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['sample', 'fastq_1', 'fastq_2'])
        for sample, accession, genome, paths in cases:
            writer.writerow([sample, paths[0], paths[1] if len(paths) == 2 else ''])
    subprocess.run(['nextflow', 'run', str(ROOT), '-c', str(ROOT / 'tests/hybrid_native.config'),
        '--input_csv', str(work / 'samples.csv'), '--fasta', str(work / 'common.fasta'),
        '--chromosome_panel', str(work / 'panel.fasta'), '--outdir', str(work / 'results'),
        '--orientation_reference', str(work / 'common.fasta'),
        '--skip_trimming', '--skip_dedup', '--skip_plasmid_detection', '--max_reads', '1800',
        '--max_cpus', '2', '--max_memory', '2.GB', '--annotation_enabled', 'false',
        '--skip_host_removal', '--skip_taxon_extraction', '--ompa_typing_enabled', 'false', '--mlst_enabled', 'false', '--ct_typing_enabled', 'false', '-ansi-log', 'false', '-resume',
        *(['--assembly_read_correction','--assembly_read_merging','--assembly_genome_size','6000'] if args.preprocess else [])],
        env=env, cwd=work, check=True)
    for sample, accession, genome, paths in cases:
        result = work / 'results'
        selected = json.loads((published_sample_file(result / f'assembly/hybrid/{sample}/{sample}.hybrid.json')).read_text())
        assert selected['assembly_reference'] == accession, selected
        assert selected['hybrid_contig_bases'] > 3000, selected
        consensus = hybrid.read_fasta(result / f'consensus/{sample}.consensus.fa')['hybrid_' + sample]
        assert len(consensus) == len(genome), (sample, len(consensus), len(genome))
        assert consensus[1000:4500] == genome[1000:4500], sample
        assert 'N' in consensus[:200], 'Uncovered reference sequence was exported as called'
        with gzip.open(result / f'variants/{sample}.filtered.vcf.gz', 'rt') as handle:
            variants = [line.split('\t') for line in handle if not line.startswith('#')]
        assert variants and all(record[0] == 'NC_000117.1' for record in variants), sample
        assert any(int(record[1]) == 1801 for record in variants), 'Private SNP missing from common-reference VCF'
        if sample == 'b':
            assert len(variants) > 30, 'Differences already present in selected chromosome were lost'
        common_header = subprocess.check_output(['samtools', 'view', '-H', str(result / f'bam/{sample}.final.bam')], text=True)
        assembly_header = subprocess.check_output(['samtools', 'view', '-H', str(result / f'assembly/bam/{sample}.final.bam')], text=True)
        assert 'SN:NC_000117.1' in common_header and f'SN:hybrid_{sample}' in assembly_header
        report = json.loads((published_sample_file(result / f'reports/per_sample/{sample}/{sample}.summary.json')).read_text())
        assert report['assembly_reference'] == accession and report['variant_reference'] == 'NC_000117.1', report
        assert report['denovo_status'] == 'ASSEMBLED' and report['assembly_method'] == 'hybrid-reference'
        assert report['filtered_variants'] == len(variants)
        assert report['orientation_status'] in ['REFERENCE_ORIENTED','REFERENCE_ORIGIN_MASKED']
        if args.rotated_reference and sample=='b':
            source_orientation=json.loads((published_sample_file(result/'assembly/reference_orientation/b/b.reference_orientation.json')).read_text())
            assert source_orientation['orientation_input_strand']=='-'
            assert source_orientation['orientation_rotation']>0
            assert report['orientation_input_strand']=='+'
        if args.preprocess:
            assert report['assembly_read_correction']=='LIGHTER'
            if sample=='a':
                assert report['assembly_read_merging']=='FLASH' and report['assembly_merged_pairs']>0
                if args.merged_only:assert report['assembly_unmerged_pairs']==0
            else:
                assert report['assembly_read_merging']=='SKIPPED_SINGLE_END'
        print(sample, accession, len(variants), report['qc_status'])
    print('PASS: different selected chromosomes, SPAdes/indel grafting, masking, common-coordinate BAMs/VCFs and reporting')
    if args.mock_gatk:
        print('Caller validation used the bcftools test stand-in, not real GATK/Parabricks.')
    print(work)


if __name__ == '__main__':
    main()
