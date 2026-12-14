import importlib.util
import os
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
import plasmid_circular as tools


class CircularPlasmidTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        previous = Path.cwd()
        os.chdir(self.tmp.name)
        self.addCleanup(os.chdir, previous)
        self.reference = 'ACGT' * 100
        self.selection = dict(contig='p', rotation=200)
        for filename in ['a.mask', 'b.mask']:
            Path(filename).write_text('')
        for filename in ['a.vcf', 'b.vcf']:
            self.vcf(filename, [])

    def vcf(self, path, rows):
        Path(path).write_text('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n' +
            ''.join(f'p\t{pos}\t.\t{ref}\t{alt}\t100\tPASS\t.\tGT\t1\n' for pos, ref, alt in rows))

    def merge(self, a=None, b=None):
        return tools.merge_consensus(self.reference, self.selection,
            [a if a is not None else [10]*400, b if b is not None else [10]*400],
            [tools.mask_values('a.mask','p',400),tools.mask_values('b.mask','p',400)],
            ['a.vcf','b.vcf'],'sample',5)

    def test_junction_depth_recovered_without_summing(self):
        a=[10]*400; b=[20]*400
        a[:50]=[0]*50; a[-50:]=[0]*50
        b[:50]=[0]*50; b[-50:]=[0]*50
        units,depth,mask,_=self.merge(a,b)
        self.assertEqual(''.join(units),self.reference)
        self.assertEqual(depth[0],20)
        self.assertEqual(depth[200],10)
        self.assertFalse(any(mask))

    def test_uncovered_and_rejected_bases_remain_masked(self):
        Path('b.mask').write_text('p\t200\t203\n')
        units,_,mask,_=self.merge([0]*400,[0]*400)
        self.assertEqual(''.join(units),'N'*400)
        self.assertTrue(all(mask))
        units,_,_,_=self.merge()
        self.assertEqual(''.join(units[:3]),'NNN')

    def test_rotated_origin_snp_is_called(self):
        self.vcf('b.vcf',[(201,'A','T')])
        units,_,_,_=self.merge()
        self.assertEqual(units[0],'T')

    def test_insertions_and_deletions_preserved(self):
        self.vcf('a.vcf',[(151,'G','GAA'),(171,'GT','G')])
        units,_,_,_=self.merge()
        expected=self.reference[:151]+'AA'+self.reference[151:171]+self.reference[172:]
        self.assertEqual(''.join(units),expected)

    def test_origin_spanning_deletion_preserved(self):
        self.vcf('b.vcf',[(199,'GTAC','G')])
        units,_,_,_=self.merge()
        self.assertEqual(units[398],'G')
        self.assertEqual(units[399],'')
        self.assertEqual(units[:2],['',''])
        self.assertEqual(len(''.join(units)),397)

    def test_seam_indel_is_conservatively_masked(self):
        self.vcf('a.vcf',[(300,'TAC','T')])
        units,_,_,reasons=self.merge()
        self.assertEqual(units[299:302],['N']*3)
        self.assertEqual(reasons['indel_crosses_evidence_seam'],1)

    def test_masked_variant_not_applied(self):
        Path('a.mask').write_text('p\t150\t151\n')
        self.vcf('a.vcf',[(151,'G','GAA')])
        units,_,_,_=self.merge()
        self.assertEqual(units[150],'N')
        self.assertEqual(len(''.join(units)),400)

    def test_duplicate_depth_coordinates_rejected(self):
        Path('depth.tsv').write_text('p\t1\t5\np\t1\t5\n')
        with self.assertRaises(ValueError):tools.depth_values('depth.tsv','p',400)

    def test_overlapping_variant_events_are_masked(self):
        self.vcf('a.vcf',[(151,'GT','G'),(152,'T','A')])
        units,_,_,reasons=self.merge()
        self.assertEqual(units[150:152],['N','N'])
        self.assertEqual(reasons['overlapping_variants'],2)

    def test_candidate_alignment_recovers_bases_and_checks_fasta(self):
        alternate=self.reference[:10]+'T'+self.reference[11:]
        cs='='+self.reference[:10].lower()+'*gt='+self.reference[11:].lower()
        Path('candidates.paf').write_text(f'A\t400\t0\t400\t+\tp\t800\t0\t400\t400\t400\t60\tcs:Z:={self.reference.lower()}\n'+
            f'B\t400\t0\t400\t+\tp\t800\t0\t400\t399\t400\t60\tcs:Z:{cs}\n')
        units=tools.candidate_units({'A':self.reference,'B':alternate},'candidates.paf',self.reference,'p')
        self.assertEqual(''.join(units['A']),self.reference)
        self.assertEqual(''.join(units['B']),alternate)
        with self.assertRaises(ValueError):
            tools.candidate_units({'A':self.reference,'B':self.reference},'candidates.paf',self.reference,'p')

    def sam(self,path,rows):
        Path(path).write_text(''.join(f'{name}\t{flag}\tp\t{pos}\t40\t{cigar}\t=\t1\t0\t*\t*\n' for name,flag,pos,cigar in rows))

    def test_reads_and_duplicates_counted_once_across_views(self):
        self.sam('a.sam',[('one',64,151,'30M'),('copy',64,151,'30M')])
        self.sam('b.sam',[('one',64,351,'30M'),('copy',64,351,'30M')])
        evidence=tools.mapped_evidence(['a.sam','b.sam'],'p',400,200,20,False)
        self.assertEqual(evidence['mapped_reads'],1)
        self.assertEqual(evidence['mapped_fragments'],1)
        evidence=tools.mapped_evidence(['a.sam','b.sam'],'p',400,200,20,True)
        self.assertEqual(evidence['mapped_reads'],2)

    def test_junction_read_count_and_missing_mate(self):
        self.sam('a.sam',[('one',128,11,'30M')])
        self.sam('b.sam',[('one',64,191,'30M'),('one',128,211,'30M')])
        evidence=tools.mapped_evidence(['a.sam','b.sam'],'p',400,200,20,False)
        self.assertEqual(evidence['mapped_reads'],2)
        self.assertEqual(evidence['mapped_fragments'],1)
        self.assertEqual(evidence['circular_junction_reads'],1)

    def test_confident_detection_can_have_ambiguous_identity(self):
        observed=list(self.reference)
        candidates={'A':list(self.reference),'B':list(self.reference)}
        candidates['B'][10]='T'
        result=tools.identify(self.reference,observed,candidates,2,True,100)
        self.assertEqual(result['identification_status'],'AMBIGUOUS_WITHIN_PANEL')
        candidates['B'][20]='T'
        result=tools.identify(self.reference,observed,candidates,2,True,100)
        self.assertEqual(result['compatible_candidates'],['A'])
        self.assertEqual(result['identification_status'],'DISTINGUISHED_AT_ASSESSED_SITES')
        observed[20]='N'
        result=tools.identify(self.reference,observed,candidates,2,True,100)
        self.assertEqual(result['identification_status'],'AMBIGUOUS_WITHIN_PANEL')

    def test_indels_and_insufficient_coverage_do_not_assign_identity(self):
        candidates={'A':list(self.reference),'B':list(self.reference)}
        candidates['B'][10:12]=['','']
        result=tools.identify(self.reference,list(self.reference),candidates,2,True,100)
        self.assertEqual(result['identification_status'],'AMBIGUOUS_WITHIN_PANEL')
        result=tools.identify(self.reference,list('N'*400),candidates,2,True,100)
        self.assertEqual(result['identification_status'],'INSUFFICIENT_DIAGNOSTIC_COVERAGE')
        result=tools.identify(self.reference,list(self.reference),candidates,2,False,10)
        self.assertEqual(result['identification_status'],'INSUFFICIENT_PLASMID_EVIDENCE')


if __name__=='__main__':unittest.main()
