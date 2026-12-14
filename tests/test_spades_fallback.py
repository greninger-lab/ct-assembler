import gzip
import importlib.util
import json
import os
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest

spec = importlib.util.spec_from_file_location('hybrid', Path(__file__).parents[1] / 'bin/hybrid_reference.py')
hybrid = importlib.util.module_from_spec(spec)
spec.loader.exec_module(hybrid)


class FallbackTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        previous = Path.cwd()
        os.chdir(temp.name)
        self.addCleanup(os.chdir, previous)
        with gzip.open('contigs.gz', 'wt') as handle:
            handle.write('')

    def status(self, state='REFERENCE_ONLY_ASSEMBLY_FAILED', reason='INVALID_KMER_COVERAGE_HISTOGRAM', code=64, sample='sample'):
        Path('status.tsv').write_text('sample\tdenovo_status\tdenovo_reason\tdenovo_exit_code\n'
                                     f'{sample}\t{state}\t{reason}\t{code}\n')

    def test_expected_failure_allows_empty_contigs_and_preserves_reason(self):
        self.status()
        hybrid.finalize_assembly_contigs('contigs.gz', 'contigs.fasta', 'status.tsv', 'sample')
        self.assertEqual(Path('contigs.fasta').read_text(), '')
        Path('metadata.json').write_text(json.dumps(dict(sample='sample', denovo_status='NO_TARGET_READS',
             denovo_contigs=0, hybrid_contig_bases=0, hybrid_status='REFERENCE_ONLY_NO_ACCEPTED_ALIGNMENTS')))
        hybrid.apply_denovo_status('metadata.json', 'status.tsv', 'sample', 'output.json')
        data = json.loads(Path('output.json').read_text())
        self.assertEqual(data['denovo_status'], 'REFERENCE_ONLY_ASSEMBLY_FAILED')
        self.assertEqual(data['denovo_reason'], 'INVALID_KMER_COVERAGE_HISTOGRAM')
        self.assertEqual(data['denovo_exit_code'], '64')

    def test_successful_empty_and_unmarked_empty_outputs_are_errors(self):
        for status in ['', 'status.tsv']:
            self.status('ASSEMBLED', 'NONE', 0)
            with self.assertRaisesRegex(ValueError, 'empty contig'):
                hybrid.finalize_assembly_contigs('contigs.gz', 'contigs.fasta', status, 'sample')

    def test_successful_spades_and_unicycler_contigs_are_preserved(self):
        Path('valid.fasta').write_text('>contig\nACGTN\n')
        self.status('ASSEMBLED', 'NONE', 0)
        for status in ['status.tsv', '']:
            hybrid.finalize_assembly_contigs('valid.fasta', 'output.fasta', status, 'sample')
            self.assertEqual(hybrid.read_fasta('output.fasta'), {'contig': 'ACGTN'})

    def test_partial_contigs_cannot_be_used_after_failure(self):
        self.status()
        Path('partial.fasta').write_text('>partial\nACGT\n')
        with self.assertRaisesRegex(ValueError, 'must not be used'):
            hybrid.finalize_assembly_contigs('partial.fasta', 'out.fasta', 'status.tsv', 'sample')

    def test_wrong_sample_and_unknown_failure_codes_are_errors(self):
        self.status(sample='other')
        with self.assertRaisesRegex(ValueError, 'sample'):
            hybrid.read_denovo_status('status.tsv', 'sample')
        self.status(code=137)
        with self.assertRaisesRegex(ValueError, 'Unexpected'):
            hybrid.read_denovo_status('status.tsv', 'sample')

    def test_no_contigs_after_success_can_use_reference(self):
        self.status('REFERENCE_ONLY_NO_CONTIGS', 'NO_CONTIGS', 0)
        hybrid.finalize_assembly_contigs('contigs.gz', 'contigs.fasta', 'status.tsv', 'sample')

    def test_no_target_reads_remains_distinct_from_assembly_failure(self):
        Path('metadata.json').write_text(json.dumps(dict(sample='sample', denovo_status='NO_TARGET_READS')))
        hybrid.apply_denovo_status('metadata.json', '', 'sample', 'output.json')
        self.assertEqual(json.loads(Path('output.json').read_text())['denovo_reason'], 'NO_TARGET_READS')

    def test_empty_contigs_build_the_selected_template_without_contig_evidence(self):
        Path('selected.fasta').write_text('>NC_000999.1\nACGTACGT\n')
        Path('empty.fasta').touch()
        Path('empty.paf').touch()
        Path('selection.json').write_text(json.dumps(dict(sample='sample', assembly_reference='NC_000999.1')))
        hybrid.hybrid(SimpleNamespace(sample='sample', reference='selected.fasta', contigs='empty.fasta',
             paf='empty.paf', selection='selection.json', min_mapq=20, min_identity=0.95,
             min_alignment=500, max_indel=10000))
        self.assertEqual(hybrid.read_fasta('sample.hybrid.fasta'), {'hybrid_sample':'ACGTACGT'})
        self.status()
        hybrid.apply_denovo_status('sample.hybrid.json', 'status.tsv', 'sample', 'output.json')
        metadata=json.loads(Path('output.json').read_text())
        self.assertEqual(metadata['assembly_reference'], 'NC_000999.1')
        self.assertEqual(metadata['hybrid_contig_bases'], 0)
        self.assertEqual(metadata['denovo_status'], 'REFERENCE_ONLY_ASSEMBLY_FAILED')


if __name__ == '__main__':
    unittest.main()
