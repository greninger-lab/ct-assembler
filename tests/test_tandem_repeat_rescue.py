import importlib.util,io,json,os,random,tempfile,unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
ROOT=Path(__file__).resolve().parents[1]
HELPER=ROOT/'bin/gap_fill.py' if (ROOT/'bin/gap_fill.py').exists() else Path(__file__).with_name('gap_fill.py')
spec=importlib.util.spec_from_file_location('gap',HELPER);g=importlib.util.module_from_spec(spec);spec.loader.exec_module(g)
def cs(query,target):
    result=[];matches=''
    for a,b in zip(query,target):
        if a==b:matches+=a
        else:
            if matches:result.append('='+matches);matches=''
            result.append('*'+b+a)
    if matches:result.append('='+matches)
    return ''.join(result)
def paf(reference,qs,qe,ts,te,tag=None):
    query,target=reference[qs:qe],reference[ts:te]
    matching=sum(a==b for a,b in zip(query,target))
    if tag:matching=sum(len(t)-1 for t in g.CS.findall(tag) if t.startswith('='))
    return '\t'.join(map(str,['ref',len(reference),qs,qe,'+','ref',len(reference),ts,te,matching,max(len(query),len(target)),0]))+'\tcs:Z:'+(tag or cs(query,target))+'\n'
class TandemTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        old=Path.cwd();os.chdir(self.tmp.name);self.addCleanup(os.chdir,old)
        rng=random.Random(23);self.unit=''.join(rng.choice('ACGT') for _ in range(100))
    def candidates(self,reference,alignments,enabled=True,rejected='',variants=None):
        Path('ref.fa').write_text('>ref\n'+reference+'\n');Path('tiles.fa').write_text('>tile\nACGT\n');Path('tiles.paf').write_text('')
        Path('low.bed').write_text(f'ref\t0\t{len(reference)}\n');Path('rejected.bed').write_text(rejected);Path('repeats.paf').write_text(alignments)
        if variants:Path('accepted.vcf').write_text(variants)
        g.candidates(SimpleNamespace(reference='ref.fa',tiles='tiles.fa',paf='tiles.paf',low_depth='low.bed',rejected='rejected.bed',
          reference_repeats='repeats.paf',variants='accepted.vcf' if variants else None,min_alignment=500,min_identity=.99,min_mapq=20,tandem_repeats=enabled))
        return json.loads(Path('gap_candidates.json').read_text())
    def test_complex_tandem_requires_explicit_enable(self):
        r=self.unit*5;align=paf(r,0,400,100,500)
        self.assertEqual(self.candidates(r,align,False),{})
        evidence=self.candidates(r,align);self.assertEqual(len(evidence),500)
        self.assertEqual(set(evidence.values()),{'reference_tandem_repeat'})
    def test_simple_repeats_and_diagonal_alignments_are_rejected(self):
        for r in ['A'*500,'ACGT'*125]:self.assertEqual(self.candidates(r,paf(r,0,400,100,500)),{})
        r=self.unit*5;self.assertEqual(self.candidates(r,paf(r,0,500,0,500)),{})
    def test_short_shifts_are_rejected_even_with_complex_dna(self):
        r=self.unit[:25]*20;self.assertEqual(self.candidates(r,paf(r,0,475,25,500)),{})
    def test_copy_specific_difference_vetoes_every_linked_copy(self):
        r=list(self.unit*5);r[230]='A' if r[230]!='A' else 'C';r=''.join(r)
        evidence=self.candidates(r,paf(r,0,400,100,500))
        for p in (30,130,230,330,430):self.assertNotIn('ref:'+str(p),evidence)
        self.assertIn('ref:20',evidence)
    def test_rejected_variant_propagates_to_all_copies(self):
        r=self.unit*5;evidence=self.candidates(r,paf(r,0,400,100,500),rejected='ref\t230\t231\n')
        for p in (30,130,230,330,430):self.assertNotIn('ref:'+str(p),evidence)
    def test_accepted_variant_propagates_to_all_copies(self):
        r=self.unit*5;alt='A' if r[230]!='A' else 'C'
        v=f'##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nref\t231\t.\t{r[230]}\t{alt}\t50\tPASS\t.\n'
        evidence=self.candidates(r,paf(r,0,400,100,500),variants=v)
        for p in (30,130,230,330,430):self.assertNotIn('ref:'+str(p),evidence)
    def test_tandem_indels_protect_both_alignment_sides(self):
        r=self.unit*4+'T'+self.unit;align=paf(r,0,400,100,501,tag='='+self.unit*3+'-T='+self.unit)
        evidence=self.candidates(r,align)
        for p in range(295,306):self.assertNotIn('ref:'+str(p),evidence)
        for p in range(395,406):self.assertNotIn('ref:'+str(p),evidence)
        self.assertIn('ref:30',evidence)
    def test_tandem_read_depth_and_allele_support_are_required(self):
        r=self.unit*5;self.candidates(r,paf(r,0,400,100,500))
        args=SimpleNamespace(sample='sample',reference='ref.fa',mask='low.bed',low_depth='low.bed',rejected='rejected.bed',candidates='gap_candidates.json',min_depth=5,min_fraction=.9)
        pileup=f'ref\t1\t{r[0]}\t10\t..........\tIIIIIIIIII\nref\t2\t{r[1]}\t4\t....\tIIII\n'
        alt='A' if r[2]!='A' else 'C';pileup+=f'ref\t3\t{r[2]}\t10\t........{alt}{alt}\tIIIIIIIIII\n'
        with patch('sys.stdin',io.StringIO(pileup)):g.refine(args)
        metadata=json.loads(Path('sample.gap_fill.json').read_text());self.assertEqual(metadata['gap_filled_tandem_repeat_bases'],1)
        self.assertEqual(metadata['gap_fill_remaining_masked_bases'],499)
        self.assertEqual(g.bed_positions('sample.gap_filled_positions.bed'),{('ref',0)})
if __name__=='__main__':unittest.main()
