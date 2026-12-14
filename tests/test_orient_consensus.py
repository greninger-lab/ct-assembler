#!/usr/bin/env python3
import importlib.util
import json
import os
from pathlib import Path
import random
import tempfile
from types import SimpleNamespace
import unittest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('orientation', ROOT / 'bin/orient_consensus.py')
orientation = importlib.util.module_from_spec(spec)
spec.loader.exec_module(orientation)


def paf(reference, sequence, start, cs, strand='+', qstart=0, qend=None, end=None, qname='NC_000117.1'):
    qend = len(reference) if qend is None else qend
    end = start + qend - qstart if end is None else end
    return '\t'.join(map(str, [qname,len(reference),qstart,qend,strand,'chromosome',
        2*len(sequence),start,end,qend-qstart,qend-qstart,0])) + '\tcs:Z:' + cs


class OrientationTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory();self.addCleanup(tmp.cleanup)
        previous=Path.cwd();os.chdir(tmp.name);self.addCleanup(os.chdir,previous)
        rng=random.Random(813)
        self.reference=''.join(rng.choices('ACGT',k=600))

    def run_orientation(self,sequence,alignments,extra=None):
        orientation.write_fasta('input.fa',dict(chromosome=sequence,**(extra or {})))
        orientation.write_fasta('reference.fa',{'NC_000117.1':self.reference})
        orientation.prepare(SimpleNamespace(sample='sample',consensus='input.fa',reference='reference.fa'))
        Path('orientation.paf').write_text('\n'.join(alignments)+'\n' if alignments else '')
        orientation.orient(SimpleNamespace(sample='sample',consensus='input.fa',reference='orientation_reference.fasta',
            info='orientation_input.json',paf='orientation.paf',min_fraction=0.8,min_identity=0.95,max_origin_gap=100,min_alignment=1))
        return orientation.fasta('sample.consensus.fa'),json.loads(Path('sample.orientation.json').read_text())

    def test_forward_rotation_uses_reference_base_one(self):
        shift=170;sequence=self.reference[shift:]+self.reference[:shift]
        result,metadata=self.run_orientation(sequence,[paf(self.reference,sequence,len(sequence)-shift,'='+self.reference.lower())])
        self.assertEqual(result['chromosome'],self.reference)
        self.assertEqual(metadata['orientation_rotation'],len(sequence)-shift)
        self.assertEqual(metadata['orientation_status'],'REFERENCE_ORIENTED')

    def test_reverse_complement_and_rotation(self):
        reverse=self.reference.translate(orientation.COMP)[::-1]
        shift=170;sequence=reverse[shift:]+reverse[:shift]
        result,metadata=self.run_orientation(sequence,[paf(self.reference,sequence,len(sequence)-shift,'='+reverse.lower(),strand='-')])
        self.assertEqual(result['chromosome'],self.reference)
        self.assertEqual(metadata['orientation_input_strand'],'-')
        self.assertEqual(metadata['orientation_rotation'],shift)

    def test_indel_changes_origin_offset_without_changing_dna(self):
        canonical=self.reference[:150]+'GAC'+self.reference[150:]
        shift=350;sequence=canonical[shift:]+canonical[:shift]
        cs='='+self.reference[:150].lower()+'-gac='+self.reference[150:].lower()
        result,metadata=self.run_orientation(sequence,[paf(self.reference,sequence,len(sequence)-shift,cs,end=len(sequence)-shift+len(canonical))])
        self.assertEqual(result['chromosome'],canonical)
        self.assertEqual(len(result['chromosome']),len(sequence))

    def test_masked_origin_is_preserved_from_flanking_alignment(self):
        sequence='N'*50+self.reference[50:]
        result,metadata=self.run_orientation(sequence,[paf(self.reference,sequence,50,'='+self.reference[50:].lower(),qstart=50)])
        self.assertEqual(result['chromosome'],sequence)
        self.assertEqual(metadata['orientation_status'],'REFERENCE_ORIGIN_MASKED')
        self.assertEqual(metadata['orientation_reference_start'],1)

    def test_deleted_reference_origin_reports_first_retained_position(self):
        sequence=self.reference[3:]
        cs='+'+self.reference[:3].lower()+'='+sequence.lower()
        result,metadata=self.run_orientation(sequence,[paf(self.reference,sequence,0,cs,end=len(sequence))])
        self.assertEqual(result['chromosome'],sequence)
        self.assertEqual(metadata['orientation_status'],'REFERENCE_ORIGIN_DELETED')
        self.assertEqual(metadata['orientation_reference_start'],4)

    def test_reverse_masked_origin_is_preserved(self):
        canonical='N'*50+self.reference[50:]
        reverse=canonical.translate(orientation.COMP)[::-1]
        shift=170;sequence=reverse[shift:]+reverse[:shift]
        cs='='+self.reference[50:].translate(orientation.COMP)[::-1].lower()
        result,metadata=self.run_orientation(sequence,[paf(self.reference,sequence,len(sequence)-shift,cs,strand='-',qstart=50)])
        self.assertEqual(result['chromosome'],canonical)
        self.assertEqual(metadata['orientation_status'],'REFERENCE_ORIGIN_MASKED')

    def test_no_alignment_keeps_masked_genome_and_flags_status(self):
        sequence='N'*600
        result,metadata=self.run_orientation(sequence,[])
        self.assertEqual(result['chromosome'],sequence)
        self.assertEqual(metadata['orientation_status'],'NO_CONFIDENT_ALIGNMENT')
        self.assertIsNone(metadata['orientation_reference_start'])

    def test_extra_plasmid_record_is_preserved(self):
        result,_=self.run_orientation(self.reference,[paf(self.reference,self.reference,0,'='+self.reference.lower())],extra={'plasmid':'ACGT'*30})
        self.assertEqual(result['plasmid'],'ACGT'*30)

    def test_fragmented_alignments_use_union_coverage(self):
        result,metadata=self.run_orientation(self.reference,[
            paf(self.reference,self.reference,0,'='+self.reference[:300].lower(),qend=300),
            paf(self.reference,self.reference,300,'='+self.reference[300:].lower(),qstart=300)])
        self.assertEqual(result['chromosome'],self.reference)
        self.assertEqual(metadata['orientation_status'],'REFERENCE_ORIENTED')
        self.assertEqual(metadata['orientation_alignment_fraction'],1)

    def test_junction_anchor_recovers_clipped_origin_with_snp(self):
        alt=next(base for base in 'ACGT' if base!=self.reference[10])
        canonical=self.reference[:10]+alt+self.reference[11:]
        shift=170;sequence=canonical[shift:]+canonical[:shift]
        flank=150;anchor=self.reference[-flank:]+self.reference[:flank]
        cs='='+anchor[:160].lower()+'*'+alt.lower()+self.reference[10].lower()+'='+anchor[161:].lower()
        result,metadata=self.run_orientation(sequence,[
            paf(self.reference,sequence,len(sequence)-shift+11,'='+self.reference[11:].lower(),qstart=11),
            paf(anchor,sequence,len(sequence)-shift-flank,cs,qname='NC_000117.1__origin_anchor')])
        self.assertEqual(result['chromosome'],canonical)
        self.assertEqual(metadata['orientation_status'],'REFERENCE_ORIENTED')

    def test_ambiguous_strand_does_not_force_orientation(self):
        self.reference='ACGT'*150
        result,metadata=self.run_orientation(self.reference,[
            paf(self.reference,self.reference,0,'='+self.reference.lower()),
            paf(self.reference,self.reference,0,'='+self.reference.lower(),strand='-')])
        self.assertEqual(result['chromosome'],self.reference)
        self.assertEqual(metadata['orientation_status'],'AMBIGUOUS_STRAND')

    def test_inconsistent_alignment_is_rejected(self):
        with self.assertRaisesRegex(ValueError,'disagree'):
            self.run_orientation(self.reference,[paf(self.reference,self.reference,0,'='+'A'*600)])


if __name__=='__main__':unittest.main()
