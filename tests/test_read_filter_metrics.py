import gzip
import importlib.util
import json
import os
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest

spec=importlib.util.spec_from_file_location('filters',Path(__file__).parents[1]/'bin/read_filter_metrics.py')
f=importlib.util.module_from_spec(spec);spec.loader.exec_module(f)


class FilterTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        old=Path.cwd();os.chdir(self.tmp.name);self.addCleanup(os.chdir,old)

    def fastq(self,name,ids):
        with gzip.open(name,'wt') as h:
            for identifier in ids:h.write('@'+identifier+'\nACGT\n+\nIIII\n')
        return name

    def test_pair_counts_and_casava_mate_ids(self):
        a=self.fastq('a.gz',['x/1','y/1']);b=self.fastq('b.gz',['x/2','y/2'])
        self.assertEqual(f.count([a,b]),4)
        self.assertEqual(f.count([a]),2)

    def test_malformed_fastq_and_out_of_order_mates_fail(self):
        a=self.fastq('a.gz',['x/1','y/1']);b=self.fastq('b.gz',['y/2','x/2'])
        with self.assertRaisesRegex(ValueError,'unsynchronized'):f.count([a,b])
        Path('bad').write_text('@x\nACGT\n+\nII\n')
        with self.assertRaisesRegex(ValueError,'Malformed'):f.count(['bad'])

    def test_zero_target_is_reported_and_disabled_filtering_is_explicit(self):
        raw=self.fastq('raw.gz',['x','y']);host=self.fastq('host.gz',['y']);empty=self.fastq('empty.gz',[])
        args=SimpleNamespace(sample='s',raw=[raw],host=[host],trimmed=[host],target=[empty],
            host_enabled=True,target_enabled=True,taxid=813,include_parents=False,
            host_database='/container/host',standard_database='/container/standard')
        f.run(args);row=json.loads(Path('s.read_filter.json').read_text())['summary']
        self.assertEqual((row['host_removed_reads'],row['host_filtered_reads']), (1,1))
        self.assertEqual(row['taxon_extraction_status'],'NO_TARGET_READS')
        self.assertEqual(row['scrubbed_reads'],0)
        args.host_enabled=False
        with self.assertRaisesRegex(ValueError,'Disabled host'):f.run(args)


if __name__=='__main__':unittest.main()
