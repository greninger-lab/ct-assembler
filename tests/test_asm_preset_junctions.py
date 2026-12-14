import importlib.util
from pathlib import Path
import unittest
from unittest.mock import patch

spec=importlib.util.spec_from_file_location('support',Path(__file__).with_name('asm_preset_read_support.py'))
support=importlib.util.module_from_spec(spec);spec.loader.exec_module(support)


class JunctionTests(unittest.TestCase):
    def sam(self,name,flag,pos,cigar,bases,quality):
        return '\t'.join(map(str,[name,flag,'hybrid',pos,60,cigar,'*',0,0,bases,quality]))

    def test_clipped_reads_and_overlapping_mates_count_fragments_once(self):
        seq='ACGT'*100
        reads=[self.sam('pair',0,81,'5S40M','NNNNN'+seq[80:120],'I'*45),
            self.sam('pair',16,81,'40M',seq[80:120],'I'*40),
            self.sam('other',0,81,'40M',seq[80:120],'I'*40)]
        with patch.object(support.subprocess,'check_output',return_value='\n'.join(reads)):
            result=support.junction_support(Path('bam'),'hybrid',100,seq)
        self.assertEqual((result['reads'],result['fragments'],result['forward'],result['reverse']),(3,2,2,1))

    def test_gap_soft_clip_low_quality_and_wrong_sequence_do_not_support_join(self):
        seq='ACGT'*100
        mismatch=list(seq[80:120]);mismatch[15]='T' if mismatch[15]!='T' else 'A'
        reads=[self.sam('gapped',0,81,'20M1I20M',seq[80:100]+'A'+seq[100:120],'I'*41),
            self.sam('clipped',0,81,'20M20S',seq[80:120],'I'*40),
            self.sam('lowQ',0,81,'40M',seq[80:120],'!'*40),
            self.sam('wrong',0,81,'40M',''.join(mismatch),'I'*40)]
        with patch.object(support.subprocess,'check_output',return_value='\n'.join(reads)):
            self.assertEqual(support.junction_support(Path('bam'),'hybrid',100,seq)['reads'],0)


if __name__=='__main__':unittest.main()
