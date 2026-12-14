#!/usr/bin/env python3
"""DB-free Bakta routing test using the real assembly, remapping and reporting steps."""
import argparse
import csv
import json
from pathlib import Path
from output_paths import published_sample_file
import subprocess
import sys
import tempfile


def fasta_lengths(path):
    lengths = {}
    for line in path.read_text().splitlines():
        if line.startswith('>'):
            name = line[1:].split()[0]
            lengths[name] = 0
        else:
            lengths[name] += len(line.strip())
    return lengths


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workdir', type=Path)
    args = parser.parse_args()
    root = (args.workdir or Path(tempfile.mkdtemp(prefix='ct-annotation-smoke-'))).resolve()
    pipeline = Path(__file__).resolve().parents[1]
    subprocess.run([sys.executable, str(pipeline/'tests/smoke.py'), '--workdir', str(root)], check=True)
    subprocess.run([
        'nextflow', 'run', str(pipeline), '--input', 'samplesheet.csv', '--fasta', 'reference.fasta', '--assembly_method', 'reference',
        '--outdir', 'annotation-results', '--max_reads', '600', '--max_cpus', '2', '--max_memory', '4.GB',
        '--skip_plasmid_detection', '--annotation_enabled', 'true', '--annotation_min_coverage', '50',
        '--bakta_db', str(pipeline/'tests/fixtures'), '--skip_host_removal', '--skip_taxon_extraction', '--ompa_typing_enabled', 'false', '--mlst_enabled', 'false', '--ct_typing_enabled', 'false',
        '-c', str(pipeline/'tests/annotation_reporting.config'), '-profile', 'docker', '-ansi-log', 'false', '-resume',
    ], cwd=root, check=True)
    with (root/'annotation-results/reports/ct_assembler_all_samples_summary.csv').open() as handle:
        rows = {row['sample']: row for row in csv.DictReader(handle)}
    assert set(rows) == {'paired', 'single', 'unmapped'}
    assert rows['unmapped']['annotation_status'] == 'SKIPPED_LOW_CALLED_FRACTION'
    for sample in ['paired', 'single']:
        assert rows[sample]['annotation_status'] == 'COMPLETE', rows[sample]
        assert [rows[sample][key] for key in ['annotation_cds','annotation_trna','annotation_rrna']] == ['1','1','1']
        annotation = root/'annotation-results/annotation/chromosome'
        lengths = fasta_lengths(annotation/f'{sample}.chromosome.fna')
        assert lengths == {sample: 4001}, 'Annotation did not use the sample ID, an all-N contig was annotated, or an indel was lost'
        header = subprocess.check_output(['samtools','view','-H',str(annotation/f'{sample}.chromosome.annotation.bam')], text=True)
        observed = {}
        for line in header.splitlines():
            if line.startswith('@SQ\t'):
                fields = dict(field.split(':',1) for field in line.split('\t')[1:])
                observed[fields['SN']] = int(fields['LN'])
        assert observed == lengths, 'Annotation BAM uses original reference coordinates instead of consensus coordinates'
        assert (published_sample_file(root/f'annotation-results/reports/per_sample/{sample}/{sample}_ct_assembler_report.pdf')).is_file()
        separate = root/'annotation-results/annotation/chromosome'
        assert fasta_lengths(separate/f'{sample}.chromosome.fna') == lengths
        assert (separate/f'{sample}.chromosome.gbff').is_file()
        assert (separate/f'{sample}.chromosome.gff3').is_file()
        split_bam = separate/f'{sample}.chromosome.annotation.bam'
        split_header = subprocess.check_output(['samtools','view','-H',str(split_bam)], text=True)
        assert [line for line in split_header.splitlines() if line.startswith('@SQ\t')] == [line for line in header.splitlines() if line.startswith('@SQ\t')]
        assert Path(str(split_bam)+'.bai').is_file()
        mapping=json.loads((root/f'annotation-results/annotation/{sample}.annotation_mapping.json').read_text())
        retained=root/f'annotation-results/bam/{sample}.final.bam'
        retained_names={line.split('\t')[0] for line in subprocess.check_output(['samtools','view',str(retained)],text=True).splitlines()}
        annotated_names={line.split('\t')[0] for line in subprocess.check_output(['samtools','view',str(split_bam)],text=True).splitlines()}
        assert annotated_names<=retained_names, 'Annotation mapping added reads absent from the selected assembly BAM'
        assert mapping['extracted_read_ends']<=int(rows[sample]['ref_mapped_reads'])
        assert not (root/f'annotation-results/annotation/{sample}.fna').exists()
        assert not (root/f'annotation-results/annotation/{sample}.annotation.bam').exists()
    with (root/'annotation-results/ct_assembler_summary.tsv').open() as handle:
        final_rows = list(csv.DictReader(handle, delimiter='\t'))
    assert {row['sample'] for row in final_rows} == set(rows)
    assert not (root/'annotation-results/reports/ct_assembler_summary.tsv').exists()
    print(f'PASS: Bakta invocation, gating, annotation counts, report retention and consensus-coordinate BAMs. Outputs: {root}')


if __name__ == '__main__':
    main()
