#!/usr/bin/env python3
import gzip
import importlib.util
import json
import os
from pathlib import Path
import random
import shutil
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('preprocess', ROOT / 'bin/assembly_preprocess.py')
preprocess = importlib.util.module_from_spec(spec)
spec.loader.exec_module(preprocess)
COMP = str.maketrans('ACGT', 'TGCA')


class PreprocessTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        previous = Path.cwd()
        os.chdir(tmp.name)
        self.addCleanup(os.chdir, previous)
        Path('inputs').mkdir()

    def reads(self, paired=True, fragment_sizes=(220,310)):
        rng = random.Random(123)
        genome = ''.join(rng.choices('ACGT',k=3000))
        files = [Path('inputs')/f'reads_{i}.fastq.gz' for i in range(1,3 if paired else 2)]
        handles = [gzip.open(path,'wt') for path in files]
        try:
            for n in range(300):
                size = fragment_sizes[n % len(fragment_sizes)]
                start = rng.randrange(0,len(genome)-size)
                fragment = genome[start:start+size]
                seqs = [fragment[:150]]
                if paired:
                    seqs.append(fragment[-150:].translate(COMP)[::-1])
                for mate,(handle,sequence) in enumerate(zip(handles,seqs),1):
                    handle.write(f'@read{n}/{mate}\n{sequence}\n+\n'+'I'*len(sequence)+'\n')
        finally:
            for handle in handles:handle.close()
        return files

    def run_helper(self,files,**options):
        args=dict(sample='sample',reads=files,correction=False,merging=False,genome_size=3000,threads=2,
                  merge_min_overlap=20,merge_max_overlap=300,merge_max_mismatch=0.1)
        args.update(options)
        before={file:file.read_bytes() for file in files}
        layout=preprocess.preprocess(SimpleNamespace(**args))
        self.assertEqual(before,{file:file.read_bytes() for file in files},'Original reads were modified')
        return layout,json.loads(Path('sample.assembly_preprocess.json').read_text())

    def test_disabled_preprocessing_preserves_pairs_and_does_not_call_tools(self):
        files=self.reads()
        with patch.object(preprocess.subprocess,'run',side_effect=AssertionError('Unexpected tool invocation')):
            layout,metadata=self.run_helper(files)
        self.assertEqual(layout,'paired')
        self.assertEqual(metadata['assembly_input_read_pairs'],300)
        self.assertEqual(preprocess.stats(['assembly_1.fastq.gz','assembly_2.fastq.gz']),preprocess.stats(files))

    def test_single_end_merging_is_skipped(self):
        files=self.reads(paired=False)
        with patch.object(preprocess.subprocess,'run',side_effect=AssertionError('Unexpected tool invocation')):
            layout,metadata=self.run_helper(files,merging=True)
        self.assertEqual(layout,'single')
        self.assertEqual(metadata['assembly_read_merging'],'SKIPPED_SINGLE_END')

    def test_bad_fastq_and_mismatched_mates_fail_before_assembly(self):
        Path('bad.fq').write_text('@read\nACGT\n+\nI\n')
        with self.assertRaisesRegex(ValueError,'FASTQ'):
            preprocess.stats(['bad.fq'])
        Path('a.fq').write_text('@read1/1\nACGT\n+\nIIII\n')
        Path('b.fq').write_text('@read2/2\nACGT\n+\nIIII\n')
        with self.assertRaisesRegex(ValueError,'out of sync'):
            preprocess.stats(['a.fq','b.fq'])

    @unittest.skipUnless(shutil.which('lighter') and shutil.which('flash'),'Native Lighter and FLASH required')
    def test_real_correction_and_merging_preserve_pairs(self):
        layout,metadata=self.run_helper(self.reads(),correction=True,merging=True)
        self.assertEqual(layout,'paired_merged')
        self.assertEqual(metadata['assembly_merged_pairs'],150)
        self.assertEqual(metadata['assembly_unmerged_pairs'],150)
        self.assertEqual(metadata['assembly_read_correction'],'LIGHTER')

    @unittest.skipUnless(shutil.which('flash'),'Native FLASH required')
    def test_all_merged_input_gets_single_read_layout(self):
        layout,metadata=self.run_helper(self.reads(fragment_sizes=(180,)),merging=True)
        self.assertEqual(layout,'merged_only')
        self.assertEqual(metadata['assembly_merged_pairs'],300)
        self.assertEqual(metadata['assembly_unmerged_pairs'],0)


if __name__=='__main__':unittest.main()
