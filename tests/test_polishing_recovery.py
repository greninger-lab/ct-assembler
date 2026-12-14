import importlib.util,io,json,os,random,tempfile,unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
ROOT=Path(__file__).resolve().parents[1]/'bin'
if not (ROOT/'circular_recovery.py').exists():ROOT=Path(__file__).parent/'stage/bin'
def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
c=load('confidence',ROOT/'consensus_confidence.py');circ=load('circular',ROOT/'circular_recovery.py')
HEADER='##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n'
class RecoveryTests(unittest.TestCase):
    def setUp(self):
        t=tempfile.TemporaryDirectory();self.addCleanup(t.cleanup);p=Path.cwd();os.chdir(t.name);self.addCleanup(os.chdir,p)
        rng=random.Random(16);self.seq=''.join(rng.choice('ACGT') for _ in range(200))
        Path('ref.fa').write_text('>ref\n'+self.seq+'\n')
    def prepare(self,rejected='',variant='',source='',mask='ref\t0\t3\nref\t197\t200\nref\t100\t101\n',reads=False):
        for filename,text in [('mask.bed',mask),('pre.bed','ref\t100\t101\n'),('rejected.bed',rejected),('vcf',HEADER+variant),('gvcf',HEADER+source)]:Path(filename).write_text(text)
        sam='read\t99\tref\t1\t60\t20M\t=\t180\t0\t'+self.seq[:20]+'\t'+'I'*20+'\n'
        if reads:
            Path('r1.fq').write_text('@read/1\n'+self.seq[:20]+'\n+\n'+'I'*20+'\n')
            Path('r2.fq').write_text('@read/2\n'+self.seq[-20:]+'\n+\n'+'I'*20+'\n')
        args=SimpleNamespace(sample='sample',reference='ref.fa',mask='mask.bed',preconfidence_mask='pre.bed',rejected='rejected.bed',variants='vcf',source_gvcf='gvcf',bam='bam',window=10,indel_flank=0,min_gq=20,min_depth=5,min_fraction=.8,reads_1='r1.fq' if reads else None,reads_2='r2.fq' if reads else None)
        with patch.object(circ.subprocess,'check_output',return_value=sam):circ.prepare(args,c)
        return json.loads(Path('sample.circular.prepare.json').read_text())
    def validate(self,info,low=None,alt=None,low_gq=None):
        r=next(iter(c.fasta('sample.circular.fasta').values()));lines=[];pile=[]
        for p in info['candidates']:
            rp=(p-info['offset'])%len(r);gq=0 if p==low_gq else 99
            lines.append(f'circular_sample\t{rp+1}\t.\t{r[rp]}\t<NON_REF>\t.\t.\t.\tGT:GQ\t0:{gq}\n')
            depth=4 if p==low else 10;bases='.'*depth
            if p==alt:bases='.......'+('A' if r[rp]!='A' else 'C')*3
            pile.append(f'circular_sample\t{rp+1}\t{r[rp]}\t{depth}\t{bases}\t'+ 'I'*depth+'\n')
        Path('new.gvcf').write_text(HEADER+''.join(lines))
        args=SimpleNamespace(sample='sample',reference='ref.fa',rotated_reference='sample.circular.fasta',prepared='sample.circular.prepare.json',mask='mask.bed',gvcf='new.gvcf')
        with patch('sys.stdin',io.StringIO(''.join(pile))):circ.validate(args,c)
        return json.loads(Path('sample.circular_recovery.json').read_text())
    def test_rotation_and_only_masked_boundary_bases(self):
        info=self.prepare();self.assertEqual(info['candidates'],[0,1,2,197,198,199]);self.assertEqual(next(iter(c.fasta('sample.circular.fasta').values())),self.seq[100:]+self.seq[:100])
        r=self.validate(info);self.assertEqual(r['circular_recovered_bases'],6);self.assertEqual(r['circular_final_mask_bases'],1)
    def test_depth_confidence_and_dominant_base_required(self):
        info=self.prepare();r=self.validate(info,low=0,alt=1,low_gq=2);self.assertEqual(r['circular_recovered_bases'],3)
    def test_existing_and_rejected_variants_remain_protected(self):
        v=f'ref\t3\t.\t{self.seq[2]}\t'+('A' if self.seq[2]!='A' else 'C')+'\t100\tPASS\t.\tGT:GQ\t1:99\n'
        source=f'ref\t198\t.\t{self.seq[197]}\tA\t100\tPASS\t.\tGT:GQ\t1:99\n'
        info=self.prepare(rejected='ref\t1\t2\n',variant=v,source=source)
        self.assertEqual(info['candidates'],[0,198,199])
    def test_original_fastq_restores_missing_mate(self):
        info=self.prepare(reads=True);self.assertEqual(info['selected_read_pairs'],1);self.assertEqual(info['read_source'],'trimmed_fastq_mates')
        self.assertEqual(len(list(circ.fastq_records('sample.circular_2.fastq'))),1)
    def test_fastq_mismatch_and_truncation_fail(self):
        Path('a.fq').write_text('@one/1\nACGT\n+\nIIII\n');Path('b.fq').write_text('@two/2\nACGT\n+\nIIII\n')
        with self.assertRaises(ValueError):circ.select_reads({'one':{}},'out','a.fq','b.fq')
        Path('a.fq').write_text('@one\nACGT\n+\n')
        with self.assertRaises(ValueError):list(circ.fastq_records('a.fq'))
    def test_empty_candidate_set_does_not_read_fastqs(self):
        self.prepare(mask='ref\t100\t101\n');self.assertEqual(Path('sample.circular_1.fastq').stat().st_size,0)
    def test_changed_mask_or_reference_is_rejected(self):
        info=self.prepare();Path('mask.bed').write_text('')
        with self.assertRaises(ValueError):self.validate(info)
    def deletion(self,gq='99',dp=10,ad='1,9',qual=100,mask='ref\t13\t17\n',low=None,rejected='',alt=None):
        ref=self.seq[10:20];alt=alt or ref[0]
        Path('del.vcf').write_text(HEADER+f'ref\t11\t.\t{ref}\t{alt}\t{qual}\tPASS\t.\tGT:AD:DP:GQ\t1:{ad}:{dp}:{gq}\n')
        Path('mask.bed').write_text(mask);Path('low.bed').write_text(low if low is not None else mask);Path('rejected.bed').write_text(rejected)
        args=SimpleNamespace(sample='sample',reference='ref.fa',variants='del.vcf',mask='mask.bed',low_depth='low.bed',rejected='rejected.bed',min_gq=20,min_depth=5,min_variant_quality=30,min_fraction=.8)
        return c.resolve_deletions(args)
    def test_pure_confident_deletion_clears_only_expected_low_depth(self):
        r=self.deletion();self.assertEqual(r['deletion_resolved_mask_bases'],4);self.assertEqual(r['deletion_resolved_variants'],1)
        self.assertEqual(sum(map(sum,c.load_bed('sample.deletion_resolved_mask.bed',c.fasta('ref.fa')).values())),0)
    def test_low_confidence_deletion_is_not_resolved(self):
        for args in [dict(gq='.'),dict(gq='19'),dict(dp=4,ad='0,4'),dict(ad='3,7'),dict(qual=29)]:self.assertEqual(self.deletion(**args)['deletion_resolved_mask_bases'],0)
    def test_rejected_variants_anchors_and_non_depth_masks_veto_deletion(self):
        for args in [dict(rejected='ref\t15\t16\n'),dict(mask='ref\t10\t11\nref\t13\t17\n'),dict(low='ref\t13\t14\n')]:self.assertEqual(self.deletion(**args)['deletion_resolved_mask_bases'],0)
    def test_complex_deletion_is_not_resolved(self):
        ref=self.seq[10:20];alt=ref[0]+next(b for b in 'ACGT' if b not in (ref[1],ref[-2]))+ref[-1]
        self.assertEqual(self.deletion(alt=alt)['deletion_resolved_mask_bases'],0)
    def test_qc_merge_reconciles_new_confidence_mask(self):
        Path('conf.json').write_text(json.dumps(dict(sample='sample',consensus_confidence_status='COMPLETE',consensus_confidence_added_mask_bases=10,consensus_confidence_final_mask_bases=20)))
        Path('circ.json').write_text(json.dumps(dict(sample='sample',circular_recovery_status='COMPLETE',circular_recovered_bases=5,circular_recovered_confidence_bases=3,circular_final_mask_bases=15)))
        c.merge_qc(SimpleNamespace(sample='sample',confidence='conf.json',deletions=None,circular='circ.json'))
        r=json.loads(Path('sample.consensus_qc.json').read_text());self.assertEqual(r['consensus_confidence_added_mask_bases'],7);self.assertEqual(r['consensus_confidence_final_mask_bases'],15)
    def test_qc_merge_removes_resolved_rejection_reasons(self):
        Path('conf.json').write_text(json.dumps(dict(sample='sample',consensus_confidence_status='COMPLETE',consensus_confidence_added_mask_bases=2,consensus_confidence_rejection_reasons={'LOW_OR_MISSING_REFERENCE_GQ':2})))
        Path('circ.json').write_text(json.dumps(dict(sample='sample',circular_recovered_bases=1,circular_recovered_confidence_bases=1,circular_final_mask_bases=1)))
        Path('restored.bed').write_text('ref\t0\t1\n')
        Path('rejections.tsv').write_text('chrom\tstart_0based\tend\treason\nref\t0\t1\tLOW_OR_MISSING_REFERENCE_GQ\nref\t1\t2\tLOW_OR_MISSING_REFERENCE_GQ\n')
        c.merge_qc(SimpleNamespace(sample='sample',confidence='conf.json',deletions=None,circular='circ.json',confidence_rejections='rejections.tsv',rescued='restored.bed'))
        r=json.loads(Path('sample.consensus_qc.json').read_text());self.assertEqual(r['consensus_confidence_masked_low_gq'],1);self.assertEqual(r['consensus_confidence_added_mask_bases'],1)
if __name__=='__main__':unittest.main()
