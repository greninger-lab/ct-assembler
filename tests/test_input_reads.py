"""Exercise the actual Nextflow input channel without running bioinformatics tools."""
import csv
import json
from pathlib import Path
import subprocess
import tempfile
import unittest

PIPELINE = Path(__file__).resolve().parents[1]


class InputReadsTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='ct-input-')
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.reads = self.root/'reads'
        self.reads.mkdir()

    def pair(self, prefix, style='R', suffix=''):
        paths = [self.reads/f'{prefix}_{style}{mate}{suffix}.fastq.gz' for mate in [1,2]]
        for path in paths:
            path.touch()
        return paths

    def run_input(self, *args, error=None):
        result = subprocess.run(['nextflow','run',str(PIPELINE/'tests/input_reads.nf'),'-ansi-log','false',*map(str,args)],
                                cwd=self.root, text=True, capture_output=True, timeout=60)
        log = result.stdout + result.stderr
        if error:
            self.assertNotEqual(result.returncode, 0, log)
            self.assertIn(error, log)
            return
        self.assertEqual(result.returncode, 0, log)
        line = next(line for line in result.stdout.splitlines() if line.startswith('INPUT_JSON='))
        return {row['sample']: row for row in json.loads(line.split('=',1)[1])}

    def csv(self, rows):
        path = self.root/'samples.csv'
        with path.open('w', newline='') as handle:
            writer = csv.writer(handle)
            writer.writerow(['sample','fastq_1','fastq_2'])
            writer.writerows(rows)
        return path

    def test_mixed_filename_styles_and_default_truncation(self):
        self.pair('CHIR-018C_S84_L001', suffix='_001')
        self.pair('CHIR_022C_S50_L001_51291', style='')
        self.pair('V402426844')
        self.pair('terminal_S42', style='')
        self.pair('keep_S42_suffix')
        rows = self.run_input('--indir',self.reads)
        self.assertEqual(set(rows),{'CHIR-018C_S84','CHIR_022C_S50','V402426844','terminal_S42','keep_S42_suffix'})
        self.assertEqual(rows['CHIR-018C_S84']['reads'],['CHIR-018C_S84_L001_R1_001.fastq.gz','CHIR-018C_S84_L001_R2_001.fastq.gz'])
        self.assertFalse(rows['V402426844']['single_end'])

    def test_replicate_sample_identifiers_remain_unique(self):
        self.pair('CHIR-019C_S29_L001', suffix='_001')
        self.pair('CHIR_019C_S55_L001', suffix='_001')
        self.pair('same_sample_S29_L001', suffix='_001')
        self.pair('same_sample_S55_L001', suffix='_001')
        rows = self.run_input('--indir',self.reads)
        self.assertEqual(set(rows),{'CHIR-019C_S29','CHIR_019C_S55','same_sample_S29','same_sample_S55'})
        self.assertEqual(rows['same_sample_S29']['reads'],['same_sample_S29_L001_R1_001.fastq.gz','same_sample_S29_L001_R2_001.fastq.gz'])

    def test_truncation_can_be_disabled(self):
        self.pair('sample_S1_L001')
        self.pair('sample_S1_L002')
        rows = self.run_input('--indir',self.reads,'--truncate_sample_names','false')
        self.assertEqual(set(rows),{'sample_S1_L001','sample_S1_L002'})

    def test_colliding_truncated_names_fail(self):
        self.pair('sample_S1_L001')
        self.pair('sample_S1_L002')
        self.run_input('--indir',self.reads,error="Duplicate sample name 'sample_S1'")

    def test_orphan_is_not_silently_ignored(self):
        self.pair('good')
        (self.reads/'orphan_R1.fastq.gz').touch()
        self.run_input('--indir',self.reads,error='Expected one R1 and one R2')

    def test_empty_directory_fails(self):
        (self.reads/'notes.txt').touch()
        self.run_input('--indir',self.reads,error='No paired FASTQ files found')

    def test_csv_preserves_ids_relative_paths_and_single_end_with_precedence(self):
        paths = self.pair('raw')
        single = self.reads/'single.fq'; single.touch()
        sheet = self.csv([['chosen_S84_L001','reads/'+paths[0].name,'reads/'+paths[1].name],['single','reads/single.fq','']])
        rows = self.run_input('--input_csv',sheet,'--indir',self.root/'missing')
        self.assertEqual(set(rows),{'chosen_S84_L001','single'})
        self.assertTrue(rows['single']['single_end'])

    def test_legacy_input_alias(self):
        paths = self.pair('raw')
        rows = self.run_input('--input',self.csv([['chosen',*map(str,paths)]]))
        self.assertEqual(set(rows),{'chosen'})

    def test_duplicate_csv_names_fail(self):
        a = self.pair('first'); b = self.pair('second')
        sheet = self.csv([['same',*map(str,a)],['same',*map(str,b)]])
        self.run_input('--input_csv',sheet,error="Duplicate sample name 'same'")


if __name__ == '__main__':
    unittest.main()
