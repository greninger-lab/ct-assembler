#!/usr/bin/env python3
import importlib.util
import io
import json
import os
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('gap_fill', ROOT / 'bin/gap_fill.py')
gap = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gap)


def paf(query, reference, start, end, strand='+', cs=None, mapq=0):
    oriented = query if strand == '+' else query.translate(gap.COMP)[::-1]
    return '\t'.join(map(str, ['tile', len(query), 0, len(query), strand, 'ref', len(reference), start, end,
        len(query)-1, len(query), mapq])) + '\tcs:Z:' + (cs or '=' + oriented.lower())


def repeat_paf(reference, qstart, qend, start, end, cs=None, strand='+'):
    sequence = reference[qstart:qend]
    return '\t'.join(map(str, ['ref', len(reference), qstart, qend, strand, 'ref', len(reference),
        start, end, min(qend-qstart,end-start)-1, max(qend-qstart,end-start), 0])) + '\tcs:Z:' + (cs or '=' + sequence.lower())


class GapTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        previous = Path.cwd()
        os.chdir(tmp.name)
        self.addCleanup(os.chdir, previous)

    def candidates(self, query, reference, alignments, rejected='', repeat_alignments=None):
        Path('reference.fa').write_text('>ref\n' + reference + '\n')
        Path('tiles.fa').write_text('>tile\n' + query + '\n')
        Path('low.bed').write_text(f'ref\t0\t{len(reference)}\n')
        Path('rejected.bed').write_text(rejected)
        Path('tiles.paf').write_text('\n'.join(alignments) + ('\n' if alignments else ''))
        if repeat_alignments is not None:
            Path('repeats.paf').write_text('\n'.join(repeat_alignments) + ('\n' if repeat_alignments else ''))
        gap.candidates(SimpleNamespace(reference='reference.fa', tiles='tiles.fa', paf='tiles.paf',
            low_depth='low.bed', rejected='rejected.bed', min_alignment=1, min_identity=0.8, min_mapq=20,
            reference_repeats='repeats.paf' if repeat_alignments is not None else None))
        return json.loads(Path('gap_candidates.json').read_text())

    def refine(self, pileup, mask=None):
        Path('mask.bed').write_text(mask or Path('low.bed').read_text())
        with patch('sys.stdin', io.StringIO(pileup)):
            gap.refine(SimpleNamespace(sample='sample', reference='reference.fa', mask='mask.bed',
                low_depth='low.bed', rejected='rejected.bed', candidates='gap_candidates.json',
                min_depth=5, min_fraction=0.9))
        return json.loads(Path('sample.gap_fill.json').read_text())

    def test_exact_shared_repeat_can_be_rescued_with_read_support(self):
        query = 'AAACGGTTTTAC'
        reference = query + 'GGGG' + query
        evidence = self.candidates(query, reference, [paf(query,reference,0,12), paf(query,reference,16,28)])
        self.assertEqual(len(evidence), 24)
        self.assertEqual(set(evidence.values()), {'shared_repeat'})
        pileup = ''.join(f'ref\t{pos+1}\t{reference[pos]}\t10\t..........\tIIIIIIIIII\n'
                         for pos in list(range(12))+list(range(16,28)))
        result = self.refine(pileup)
        self.assertEqual(result['gap_filled_repeat_bases'],24)
        self.assertEqual(gap.bed_positions('sample.gap_filled_mask.bed'), {('ref',i) for i in range(12,16)})

    def test_copy_specific_difference_remains_masked_in_both_copies(self):
        query = 'AAACGGTTTTAC'
        second = query[:3] + 'T' + query[4:]
        reference = query + 'GGGG' + second
        evidence = self.candidates(query,reference,[paf(query,reference,0,12),
            paf(query,reference,16,28,cs='=aaa*tc=ggttttac')])
        self.assertNotIn('ref:3',evidence)
        self.assertNotIn('ref:19',evidence)

    def test_reverse_complement_repeat(self):
        query = 'AAACGGTTTTAC'
        reference = query + 'GGGG' + query.translate(gap.COMP)[::-1]
        evidence = self.candidates(query,reference,[paf(query,reference,0,12),paf(query,reference,16,28,strand='-')])
        self.assertEqual(len(evidence),24)

    def test_single_ambiguous_placement_is_not_repeat_evidence(self):
        query = 'AAACGGTTTTAC'
        self.assertEqual(self.candidates(query,query,[paf(query,query,0,12)]),{})
        evidence = self.candidates(query,query,[paf(query,query,0,12,mapq=60)])
        self.assertEqual(set(evidence.values()),{'unique_contig'})

    def test_rejected_variants_and_uncertain_read_evidence_remain_masked(self):
        query = 'AAACGGTTTTAC'
        self.candidates(query,query,[paf(query,query,0,12,mapq=60)],rejected='ref\t0\t1\n')
        result = self.refine('ref\t1\tA\t10\t..........\tIIIIIIIIII\n'
            'ref\t2\tA\t10\t........CC\tIIIIIIIIII\n'
            'ref\t3\tA\t4\t....\tIIII\n'
            'ref\t4\tC\t10\t..........\tIIIIIIIIII\n')
        self.assertEqual(result['gap_filled_bases'],1)
        self.assertIn(('ref',0),gap.bed_positions('sample.gap_filled_mask.bed'))
        self.assertIn(('ref',1),gap.bed_positions('sample.gap_filled_mask.bed'))
        self.assertIn(('ref',2),gap.bed_positions('sample.gap_filled_mask.bed'))

    def test_zero_read_support_cannot_fill_reference(self):
        query = 'AAACGGTTTTAC'
        self.candidates(query,query,[paf(query,query,0,12,mapq=60)])
        result = self.refine('')
        self.assertEqual(result['gap_filled_bases'],0)
        self.assertEqual(result['gap_fill_remaining_masked_bases'],len(query))

    def test_reference_repeat_rescues_without_assembled_contigs(self):
        repeat = 'AAACGGTTTTAC'
        reference = repeat + 'GGGG' + repeat
        evidence = self.candidates('TTTT',reference,[],repeat_alignments=[repeat_paf(reference,16,28,0,12)])
        self.assertEqual(len(evidence),24)
        self.assertEqual(set(evidence.values()),{'reference_repeat'})
        result = self.refine(''.join(f'ref\t{p+1}\t{reference[p]}\t10\t..........\tIIIIIIIIII\n' for p in list(range(12))+list(range(16,28))))
        self.assertEqual(result['gap_filled_reference_repeat_bases'],24)
        self.assertEqual(result['gap_filled_repeat_bases'],24)

    def test_reference_copy_difference_vetoes_all_three_copies(self):
        repeat = 'AAACGGTTTTAC'
        altered = repeat[:3] + 'T' + repeat[4:]
        reference = repeat + 'GGGG' + repeat + 'GGGG' + altered
        evidence = self.candidates('TTTT',reference,[],repeat_alignments=[
            repeat_paf(reference,16,28,0,12),repeat_paf(reference,32,44,16,28,cs='=aaa*ct=ggttttac')])
        for position in [3,19,35]:self.assertNotIn('ref:'+str(position),evidence)
        self.assertEqual(len(evidence),33)

    def test_rejected_variant_vetoes_other_reference_copy_and_contig_candidate(self):
        repeat = 'AAACGGTTTTAC';reference=repeat+'GGGG'+repeat
        evidence=self.candidates(repeat,reference,[paf(repeat,reference,0,12),paf(repeat,reference,16,28)],
            rejected='ref\t3\t4\n',repeat_alignments=[repeat_paf(reference,16,28,0,12)])
        self.assertNotIn('ref:3',evidence);self.assertNotIn('ref:19',evidence)

    def test_contig_conflict_vetoes_reference_rescue(self):
        repeat='AAACGGTTTTAC';reference=repeat+'GGGG'+repeat;query=repeat[:3]+'T'+repeat[4:]
        evidence=self.candidates(query,reference,[paf(query,reference,0,12,mapq=60,cs='=aaa*ct=ggttttac')],
            repeat_alignments=[repeat_paf(reference,16,28,0,12)])
        self.assertNotIn('ref:3',evidence);self.assertNotIn('ref:19',evidence)

    def test_reference_repeat_still_requires_depth_and_dominant_reads(self):
        repeat='AAACGGTTTTAC';reference=repeat+'GGGG'+repeat
        self.candidates('TTTT',reference,[],repeat_alignments=[repeat_paf(reference,16,28,0,12)])
        result=self.refine('ref\t1\tA\t10\t........CC\tIIIIIIIIII\nref\t2\tA\t4\t....\tIIII\n')
        self.assertEqual(result['gap_filled_bases'],0)
        self.assertEqual(result['gap_filled_reference_repeat_bases'],0)

    def test_reference_repeat_no_reads_remains_masked(self):
        repeat='AAACGGTTTTAC';reference=repeat+'GGGG'+repeat
        self.candidates('TTTT',reference,[],repeat_alignments=[repeat_paf(reference,16,28,0,12)])
        result=self.refine('')
        self.assertEqual(result['gap_fill_remaining_masked_bases'],len(reference))

    def test_overlapping_and_diagonal_self_alignments_do_not_rescue(self):
        reference='A'*30
        evidence=self.candidates('TTTT',reference,[],repeat_alignments=[
            repeat_paf(reference,0,12,0,12),repeat_paf(reference,0,12,1,13)])
        self.assertEqual(evidence,{})

    def test_reference_repeat_indel_protects_both_copies(self):
        repeat='AAACGGTTTTACAAACGGTTTTAC';altered=repeat[:10]+'T'+repeat[10:]
        reference=repeat+'GGGG'+altered
        evidence=self.candidates('TTTT',reference,[],repeat_alignments=[
            repeat_paf(reference,28,53,0,24,cs='='+repeat[:10].lower()+'+t='+repeat[10:].lower())])
        for p in range(5,16):self.assertNotIn('ref:'+str(p),evidence)
        for p in range(33,44):self.assertNotIn('ref:'+str(p),evidence)
        self.assertIn('ref:0',evidence)

    def test_accepted_alternate_and_indel_flanks_are_excluded(self):
        repeat='AAACGGTTTTACAAACGGTTTTAC';reference=repeat+'GGGG'+repeat
        self.candidates('TTTT',reference,[],repeat_alignments=[repeat_paf(reference,28,52,0,24)])
        Path('accepted.vcf').write_text('##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nref\t4\t.\tC\tT\t50\tPASS\t.\nref\t11\t.\tA\tAT\t50\tPASS\t.\n')
        gap.candidates(SimpleNamespace(reference='reference.fa',tiles='tiles.fa',paf='tiles.paf',low_depth='low.bed',rejected='rejected.bed',
            min_alignment=1,min_identity=.8,min_mapq=20,reference_repeats='repeats.paf',variants='accepted.vcf'))
        evidence=json.loads(Path('gap_candidates.json').read_text())
        for p in [3,31]+list(range(5,16))+list(range(33,44)):
            self.assertNotIn('ref:'+str(p),evidence)
        self.assertIn('ref:0',evidence)

    def test_reference_repeat_cs_must_match_reference_dna(self):
        repeat='AAACGGTTTTAC';reference=repeat+'GGGG'+repeat
        with self.assertRaisesRegex(ValueError,'PAF bases disagree'):
            self.candidates('TTTT',reference,[],repeat_alignments=[repeat_paf(reference,16,28,0,12,cs='=tttcggttttac')])

    def test_pileup_indel_start_end_and_deletion_symbols(self):
        counts, indels = gap.pileup_counts('^]..$+2AC,aT*#<>', 'A')
        self.assertEqual(counts['A'],4)
        self.assertEqual(counts['T'],1)
        self.assertEqual(counts['other'],4)
        self.assertEqual(indels,1)
        with self.assertRaises(ValueError):
            gap.pileup_counts('.+AA','A')


if __name__ == '__main__':
    unittest.main()
