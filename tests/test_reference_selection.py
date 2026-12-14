#!/usr/bin/env python3
"""Exercise read-selection evidence, weak-data fallback and malformed input."""
import importlib.util
import json
import os
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('hybrid', ROOT / 'bin/hybrid_reference.py')
hybrid = importlib.util.module_from_spec(spec)
spec.loader.exec_module(hybrid)


class ReferenceSelectionTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        previous = Path.cwd()
        os.chdir(tmp.name)
        self.addCleanup(os.chdir, previous)
        hybrid.write_fasta('panel.fa', {'NC_000117.1': 'ACGT', 'NC_010280.2': 'TGCA'})
        hybrid.write_fasta('fallback.fa', {'NC_000117.1': 'ACGT'})
        self.args = SimpleNamespace(sample='sample', panel='panel.fa', fallback='fallback.fa',
            distances='distances.tsv', max_distance=0.1, max_pvalue=1e-5, min_hashes=100,
            query_source='ct_extracted')

    def select(self, evidence):
        Path('distances.tsv').write_text(evidence)
        hybrid.select(self.args)
        return json.loads(Path('sample.selection.json').read_text())

    def test_close_target_match_replaces_fallback_without_relaxing_thresholds(self):
        row = self.select('NC_010280.2\tquery\t0.1314\t0\t900/10000\n')
        self.assertEqual(row['assembly_reference'], 'NC_000117.1')
        self.assertEqual(row['selection_best_candidate'], 'NC_010280.2')
        self.assertEqual(row['selection_rejection_reasons'], 'MASH_DISTANCE_ABOVE_LIMIT')
        row = self.select('NC_010280.2\tquery\t0.00252458\t0\t9018/10000\n')
        self.assertEqual(row['assembly_reference'], 'NC_010280.2')
        self.assertEqual(row['selection_query_source'], 'ct_extracted')
        self.assertEqual(row['selection_thresholds']['max_distance'], 0.1)
        self.assertEqual(row['selection_rejection_reasons'], '')

    def test_empty_target_reads_keep_explicit_fallback(self):
        row = self.select('')
        self.assertEqual(row['selection_status'], 'FALLBACK_INSUFFICIENT_KMER_EVIDENCE')
        self.assertEqual(row['selection_rejection_reasons'], 'NO_READ_KMER_MATCHES')
        self.assertIsNone(row['selection_best_distance'])

    def test_pvalue_and_shared_hash_limits_still_apply(self):
        row = self.select('NC_010280.2\tquery\t0.001\t0.01\t2/10000\n')
        self.assertEqual(row['selection_rejection_reasons'], 'MASH_PVALUE_ABOVE_LIMIT;INSUFFICIENT_SHARED_HASHES')
        self.assertEqual(row['assembly_reference'], 'NC_000117.1')

    def test_malformed_evidence_cannot_write_selection(self):
        for value in ['nan\t0\t900/10000', '0\tinf\t900/10000', '0.001\t0\t10001/10000']:
            Path('distances.tsv').write_text('NC_010280.2\tquery\t' + value + '\n')
            with self.assertRaises(ValueError):
                hybrid.select(self.args)
            self.assertFalse(Path('sample.selection.json').exists())
        with self.assertRaisesRegex(ValueError, 'Duplicate Mash reference'):
            self.select('NC_010280.2\tquery\t0.001\t0\t900/10000\n' * 2)


if __name__ == '__main__':
    unittest.main()
