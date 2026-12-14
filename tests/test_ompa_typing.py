"""Meaningful failures and discrimination checks for experimental ompA calls."""
from collections import Counter
import importlib.util
import json
import os
from pathlib import Path
import shutil
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('ompa',ROOT/'bin/ompa_typing.py')
o=importlib.util.module_from_spec(spec);spec.loader.exec_module(o)


class OmpaTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.refs,cls.metadata,cls.info=o.database(ROOT/'assets/typing')

    def evidence(self,sequence,analysis):
        return {p:dict(forward={sequence[p]:10},reverse={sequence[p]:10}) for p in range(len(sequence))}

    def test_all_accession_backed_anchors_assign_their_reviewed_genovar(self):
        for id,sequence in self.refs.items():
            with self.subTest(id=id):
                analysis=o.candidate(sequence,True,self.refs,self.metadata)
                result=o.verify(analysis,sequence,self.evidence(sequence,analysis))
                self.assertEqual(result[:2],('EXACT_REFERENCE_MATCH',self.metadata[id]['genovar']))

    def test_masking_D_Da_markers_prevents_a_forced_call(self):
        sequence=self.refs['D_DQ064284.1'];analysis=o.candidate(sequence,True,self.refs,self.metadata)
        sites=analysis['pair_diagnostics']['Da'];self.assertGreaterEqual(len(sites),1)
        masked=''.join('N' if p in {s['position'] for s in sites} else b for p,b in enumerate(sequence))
        result=o.candidate(masked,True,self.refs,self.metadata)
        # Multiple approved Da alleles can leave a unique nearest sequence even
        # after shared markers are masked; assignment must still require reads.
        evidence=self.evidence(masked,result)
        for site in sites:evidence[site['position']]=dict(forward={},reverse={})
        self.assertEqual(o.verify(result,masked,evidence)[1],'')

    def test_exact_sequence_requires_diagnostic_read_depth(self):
        sequence=self.refs['D_DQ064284.1'];analysis=o.candidate(sequence,True,self.refs,self.metadata)
        self.assertEqual(o.verify(analysis,sequence,{})[0],'INSUFFICIENT_LOCUS_READ_SUPPORT')
        evidence=self.evidence(sequence,analysis)
        for site in analysis['pair_diagnostics']['Da']:
            p=site['position'];evidence[p]=dict(forward={sequence[p]:2},reverse={sequence[p]:2})
        self.assertEqual(o.verify(analysis,sequence,evidence)[1],'')

    def test_partial_locus_and_divergent_mosaic_do_not_assign(self):
        a=self.refs['A_DQ064279.1'];d=self.refs['D_DQ064284.1']
        partial=o.candidate(d[:600],False,self.refs,self.metadata)
        self.assertEqual(partial['status'],'PARTIAL_LOCUS')
        mosaic=a[:600]+d[600:]
        analysis=o.candidate(mosaic,True,self.refs,self.metadata)
        self.assertEqual(analysis['status'],'DIVERGENT_OR_RECOMBINANT_CANDIDATE')
        self.assertEqual(o.verify(analysis,mosaic,{})[1],'')

    def test_novel_single_SNP_needs_genovar_support_without_inventing_an_allele_id(self):
        sequence=self.refs['D_DQ064284.1'];position=150
        variant=sequence[:position]+next(b for b in 'ACGT' if b!=sequence[position])+sequence[position+1:]
        analysis=o.candidate(variant,True,self.refs,self.metadata)
        self.assertFalse(analysis['exact'])
        result=o.verify(analysis,variant,self.evidence(variant,analysis))
        self.assertEqual(result[:2],('SUPPORTED_GENOVAR','D'))

    def test_mixed_genovar_support_requires_multiple_sites_and_both_strands(self):
        sequence=self.refs['D_DQ064284.1'];analysis=o.candidate(sequence,True,self.refs,self.metadata)
        evidence=self.evidence(sequence,analysis)
        sites=analysis['pair_diagnostics']['E'][:3]
        for site in sites:
            pos=site['position'];own=sequence[pos];alt=site['alternative'][0]
            evidence[pos]=dict(forward={own:8,alt:2},reverse={own:8,alt:2})
        self.assertEqual(o.verify(analysis,sequence,evidence)[0],'MIXED_GENOVAR_EVIDENCE')
        for site in sites:evidence[site['position']]['reverse']={sequence[site['position']]:10}
        self.assertNotEqual(o.verify(analysis,sequence,evidence)[0],'MIXED_GENOVAR_EVIDENCE')

    def test_reference_manifest_corruption_is_not_silently_accepted(self):
        with tempfile.TemporaryDirectory() as temporary:
            path=Path(temporary)/'db';shutil.copytree(ROOT/'assets/typing',path)
            fasta=path/'ompa_references.fasta';fasta.write_text(fasta.read_text().replace('ATG','TTG',1))
            with self.assertRaisesRegex(ValueError,'checksum'):o.database(path)

    def test_pileup_strand_and_indel_symbols_are_parsed(self):
        forward,reverse=o.pileup_counts('^F.,Aa+2tt$*<>','C')
        self.assertEqual(forward,Counter(C=1,A=1));self.assertEqual(reverse,Counter(C=1,A=1))
        with self.assertRaisesRegex(ValueError,'indel'):o.pileup_counts('.+x','A')

    def test_reverse_and_circular_coordinate_translation(self):
        with tempfile.TemporaryDirectory() as temporary:
            path=Path(temporary)/'pileup';path.write_text('chr\t1\tT\t4\t.,Aa\tIIII\n')
            location=dict(chromosome_length=10,start=8,span=4,strand='-',contig='chr')
            counts=o.read_evidence(path,location)
            self.assertEqual(counts[1]['forward'],dict(A=1,T=1))
            self.assertEqual(counts[1]['reverse'],dict(A=1,T=1))



class SampleAwareMarkerTests(unittest.TestCase):
    def fixture(self,changes=0,masked=0,alternate_fraction=1):
        sequence=list('ATG'+'GCC'*398+'TAA')
        sites=[dict(position=p,own=['C'],alternative=['A'],competitor='other') for p in [10,13,16]]
        for site in sites:sequence[site['position']]='C'
        for site in sites[:changes]:sequence[site['position']]='A'
        for site in sites[:masked]:sequence[site['position']]='N'
        sequence=''.join(sequence)
        evidence={p:dict(forward={b:10},reverse={b:10}) for p,b in enumerate(sequence)}
        for site in sites[:changes]:
            alternative=int(10*alternate_fraction);evidence[site['position']]=dict(forward={'A':alternative,'C':10-alternative},reverse={'A':alternative,'C':10-alternative})
        analysis=dict(status='CANDIDATE',candidate_genovar='test',exact=[],pair_diagnostics={'other':sites})
        return sequence,analysis,evidence
    def test_supported_variant_uses_remaining_markers(self):
        seq,a,e=self.fixture(changes=1);details={}
        self.assertEqual(o.verify(a,seq,e,details=details)[:2],('SUPPORTED_GENOVAR','test'))
        self.assertEqual(details['comparisons'][0]['available'],2)
        self.assertEqual(details['comparisons'][0]['required'],2)
        self.assertEqual(details['excluded_sites'],1)
        self.assertEqual(o.verify(a,seq,e,sample_aware=False)[0],'INSUFFICIENT_DIAGNOSTIC_READ_SUPPORT')
    def test_cannot_reduce_two_required_markers_to_one(self):
        seq,a,e=self.fixture(changes=2);details={}
        self.assertEqual(o.verify(a,seq,e,details=details)[1],'')
        self.assertEqual(details['comparisons'][0]['required'],2)
        self.assertEqual(details['comparisons'][0]['available'],1)
    def test_no_markers_remain_no_call(self):
        seq,a,e=self.fixture(changes=3);self.assertEqual(o.verify(a,seq,e)[1],'')
    def test_masked_markers_stay_required(self):
        seq,a,e=self.fixture(masked=2);details={}
        self.assertEqual(o.verify(a,seq,e,details=details)[1],'')
        self.assertEqual(details['excluded_sites'],0)
        self.assertEqual(details['comparisons'][0]['available'],3)
    def test_uncertain_discrepancy_cannot_be_excluded(self):
        seq,a,e=self.fixture(changes=1,alternate_fraction=.5);details={}
        self.assertEqual(o.verify(a,seq,e,details=details)[1],'')
        self.assertEqual(details['excluded_sites'],0)
    def test_excluded_markers_still_screen_mixtures(self):
        seq,a,e=self.fixture(changes=3,alternate_fraction=.8)
        self.assertEqual(o.verify(a,seq,e)[0],'MIXED_GENOVAR_EVIDENCE')
    def test_missing_body_evidence_cannot_be_hidden_by_markers(self):
        seq,a,e=self.fixture();sites={s['position'] for s in a['pair_diagnostics']['other']}
        e={p:v for p,v in e.items() if p in sites}
        self.assertEqual(o.verify(a,seq,e)[0],'INSUFFICIENT_LOCUS_READ_SUPPORT')
    def test_unconfident_body_cannot_be_hidden_by_markers(self):
        seq,a,e=self.fixture()
        for p in range(300,500):e[p]=dict(forward={seq[p]:5,'T':5},reverse={seq[p]:5,'T':5})
        self.assertEqual(o.verify(a,seq,e)[0],'INSUFFICIENT_LOCUS_READ_SUPPORT')

if __name__=='__main__':unittest.main()
