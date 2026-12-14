import importlib.util
import io
import json
import os
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('confidence',ROOT/'bin/consensus_confidence.py')
confidence=importlib.util.module_from_spec(spec);spec.loader.exec_module(confidence)


def vcf(rows,sample='sample'):
    return '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+sample+'\n'+''.join(row+'\n' for row in rows)


def block(start,end,gq=99,base='A'):
    return f'ref\t{start}\t.\t{base}\t<NON_REF>\t.\t.\tEND={end}\tGT:GQ:DP:MIN_DP\t0:{gq}:10:10'


class ConfidenceTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory();self.addCleanup(tmp.cleanup)
        previous=Path.cwd();os.chdir(tmp.name);self.addCleanup(os.chdir,previous)
        Path('ref.fa').write_text('>ref\n'+'A'*100+'\n')
        Path('variants.vcf').write_text(vcf([]));Path('g.vcf').write_text(vcf([block(1,100)]))
        Path('old.bed').write_text('');Path('rescued.bed').write_text('')
        self.args=SimpleNamespace(sample='sample',reference='ref.fa',variants='variants.vcf',gvcf='g.vcf',mask='old.bed',rescued='rescued.bed',min_gq=20,min_depth=5,min_fraction=0.8,indel_flank=10,min_variant_quality=30,min_mapping_quality=20,min_base_quality=20)

    def prepare(self):
        confidence.prepare(self.args)
        return confidence.load_bed('confidence_reference_sites.bed',confidence.fasta('ref.fa'))['ref']

    def finish(self,pileups=None):
        sites=self.prepare()
        text=''.join(f'ref\t{i+1}\t{confidence.fasta("ref.fa")["ref"][i]}\t{len(bases)}\t{bases}\t'+('I'*len(bases))+'\n' for i,required in enumerate(sites) if required for bases in [(pileups or {}).get(i,'.'*10)] if bases is not None)
        args=SimpleNamespace(sample='sample',reference='ref.fa',prepared='confidence_prepared.json',sites='confidence_reference_sites.bed',mask='confidence_pre_pileup_mask.bed',original_mask='old.bed')
        with patch('sys.stdin',io.StringIO(text)):confidence.finish(args)
        return confidence.load_bed('sample.confidence_mask.bed',confidence.fasta('ref.fa'))['ref'],json.loads(Path('sample.confidence.json').read_text())

    def test_high_depth_does_not_accept_a_disagreeing_reference_base(self):
        Path('ref.fa').write_text('>ref\nG'+'A'*99+'\n')
        Path('g.vcf').write_text(vcf([block(1,100,base='G')]))
        mask,data=self.finish({0:'T'*6})
        self.assertEqual(mask[0],1)
        self.assertEqual(data['consensus_confidence_rejection_reasons']['REFERENCE_ALLELE_CONFLICT'],1)
        import csv
        with Path('sample.confidence_rejections.tsv').open() as handle:
            rows=list(csv.DictReader(handle,delimiter='\t'))
        self.assertEqual(len(rows),1)
        self.assertEqual(rows[0]['reference_fraction'],'0.000000')
        self.assertEqual(rows[0]['allele_counts'],'T:6')

    def test_reference_fraction_and_usable_depth_thresholds(self):
        mask,_=self.finish({0:'.'*4+'C',1:'.'*3+'CC',2:'.'*4,3:'*'*10})
        self.assertEqual(list(mask[:4]),[0,1,1,1])

    def test_low_genotype_quality_is_masked_despite_matching_reads(self):
        Path('g.vcf').write_text(vcf([block(1,1,gq=19),block(2,100)]))
        mask,data=self.finish()
        self.assertEqual(mask[0],1)
        self.assertEqual(data['consensus_confidence_rejection_reasons']['LOW_OR_MISSING_REFERENCE_GQ'],1)

    def test_missing_reference_confidence_and_missing_pileup_fail_closed(self):
        Path('g.vcf').write_text(vcf([block(2,100)]))
        mask,data=self.finish({1:None})
        self.assertEqual(list(mask[:2]),[1,1])
        self.assertEqual(data['consensus_confidence_rejection_reasons']['MISSING_GVCF_EVIDENCE'],1)
        self.assertEqual(data['consensus_confidence_rejection_reasons']['MISSING_USABLE_PILEUP'],1)

    def test_accepted_snp_uses_caller_confidence(self):
        Path('variants.vcf').write_text(vcf(['ref\t10\t.\tA\tC\t100\tPASS\t.\tGT:AD:DP:GQ\t1:0,10:10:99']))
        Path('g.vcf').write_text(vcf([block(1,9),'ref\t10\t.\tA\tC,<NON_REF>\t100\t.\t.\tGT:AD:DP:GQ\t1:0,10,0:10:99',block(11,100)]))
        sites=self.prepare()
        self.assertEqual(sites[9],0)
        mask,_=self.finish()
        self.assertEqual(mask[9],0)

    def test_low_quality_accepted_variant_is_not_silently_applied(self):
        Path('variants.vcf').write_text(vcf(['ref\t10\t.\tA\tC\t100\tPASS\t.\tGT:AD:DP:GQ\t1:1,9:10:19']))
        mask,data=self.finish()
        self.assertEqual(mask[9],1)
        self.assertEqual(data['consensus_confidence_rejection_reasons']['LOW_OR_MISSING_VARIANT_GQ'],1)

    def test_validated_indel_and_shifted_gvcf_anchor_keep_flanks(self):
        Path('variants.vcf').write_text(vcf(['ref\t50\t.\tA\tAC\t100\tPASS\t.\tGT:AD:DP:GQ\t1:0,10:10:99']))
        Path('g.vcf').write_text(vcf([block(1,50),'ref\t51\t.\tA\tAC,<NON_REF>\t100\t.\t.\tGT:AD:DP:GQ\t1:0,10,0:10:99',block(52,100)]))
        sites=self.prepare()
        self.assertTrue(any(sites[39:60]))
        self.assertEqual(sites[49],0)
        mask,data=self.finish()
        self.assertFalse(any(mask[39:60]))
        self.assertGreater(data['consensus_confidence_indel_flank_bases'],0)

    def test_indel_flanks_still_require_genotype_confidence(self):
        Path('variants.vcf').write_text(vcf(['ref\t50\t.\tAA\tA\t100\tPASS\t.\tGT:AD:DP:GQ\t1:0,10:10:99']))
        Path('g.vcf').write_text(vcf([block(1,48),block(49,49,gq=0),block(50,100)]))
        mask,_=self.finish()
        self.assertEqual(mask[48],1)
        self.assertEqual(mask[49],0)
        self.assertEqual(mask[50],0)

    def test_repeat_rescue_and_existing_masks_are_preserved(self):
        Path('old.bed').write_text('ref\t0\t1\n')
        Path('rescued.bed').write_text('ref\t1\t3\n')
        Path('g.vcf').write_text(vcf([block(1,3,gq=0),block(4,100)]))
        mask,data=self.finish()
        self.assertEqual(list(mask[:3]),[1,0,0])
        self.assertEqual(data['consensus_confidence_repeat_rescued_bases_preserved'],2)

    def test_strong_copy_specific_variant_prevents_reference_rescue(self):
        Path('rescued.bed').write_text('ref\t9\t10\n')
        Path('g.vcf').write_text(vcf([block(1,9),'ref\t10\t.\tA\tC,<NON_REF>\t100\t.\t.\tGT:AD:DP:GQ\t1:0,10,0:10:99',block(11,100)]))
        mask,data=self.finish()
        self.assertEqual(mask[9],1)
        self.assertEqual(data['consensus_confidence_rejection_reasons']['REPEAT_RESCUE_CONFLICTS_WITH_GVCF'],1)

    def test_uncalled_indel_evidence_masks_anchor(self):
        sites=self.prepare()
        text=''.join(f'ref\t{i+1}\tA\t10\t'+('.+2CC'*5+'.'*5 if i==0 else '.'*10)+'\t'+'I'*10+'\n' for i,required in enumerate(sites) if required)
        args=SimpleNamespace(sample='sample',reference='ref.fa',prepared='confidence_prepared.json',sites='confidence_reference_sites.bed',mask='confidence_pre_pileup_mask.bed',original_mask='old.bed')
        with patch('sys.stdin',io.StringIO(text)):confidence.finish(args)
        self.assertEqual(confidence.load_bed('sample.confidence_mask.bed',confidence.fasta('ref.fa'))['ref'][0],1)


    def with_indel(self):
        Path('variants.vcf').write_text(vcf(['ref\t50\t.\tA\tAC\t100\tPASS\t.\tGT:AD:DP:GQ\t1:0,10:10:99']))

    def test_dominant_two_strand_conflict_masks_indel_flank(self):
        self.with_indel()
        mask,data=self.finish({54:'TTTTTttttt'})
        self.assertEqual(mask[54],1)
        self.assertEqual(data['consensus_confidence_indel_flank_conflict_masked_bases'],1)
        self.assertEqual(data['consensus_confidence_masked_allele_conflict'],1)
        self.assertIn('INDEL_FLANK_ALLELE_CONFLICT',Path('sample.confidence_rejections.tsv').read_text())

    def test_indel_flank_single_strand_and_intermediate_conflicts_are_preserved(self):
        self.with_indel()
        mask,_=self.finish({54:'T'*10,55:'TTTtttt...',56:'TTTTTttttCC'})
        self.assertFalse(any(mask[54:57]))

    def test_indel_flank_missing_or_low_depth_evidence_does_not_add_mask(self):
        self.with_indel()
        mask,_=self.finish({54:None,55:'TTtt',56:'*'*10})
        self.assertFalse(any(mask[54:57]))

    def test_indel_flank_indel_payloads_do_not_supply_false_strand_support(self):
        self.with_indel()
        mask,_=self.finish({54:'T'*10+'+2tt',55:'TTTTTttttt'+('+2AC'*2)})
        self.assertFalse(any(mask[54:56]))

    def test_indel_flank_threshold_is_at_least_the_configured_fraction(self):
        self.with_indel();self.args.min_fraction=0.95
        mask,_=self.finish({54:'TTTTTtttt.'})
        self.assertEqual(mask[54],0)

    def test_indel_flank_conflict_does_not_override_accepted_variants(self):
        self.with_indel()
        mask,_=self.finish({49:'TTTTTttttt'})
        self.assertEqual(mask[49],0)

    def test_strand_parser_skips_markers_indels_and_deletions(self):
        forward,reverse=confidence.pileup_allele_strands('^].,Tt+2aA$*#-2Tt','A')
        self.assertEqual(dict(forward),{'A':1,'T':1})
        self.assertEqual(dict(reverse),{'A':1,'T':1})

    def test_malformed_sample_reference_and_pileup_are_rejected(self):
        Path('g.vcf').write_text(vcf([block(1,100)],sample='wrong'))
        with self.assertRaisesRegex(ValueError,'matching VCF sample'):self.prepare()
        Path('g.vcf').write_text(vcf([block(1,100,base='C')]))
        with self.assertRaisesRegex(ValueError,'reference allele differs'):self.prepare()
        with self.assertRaisesRegex(ValueError,'Truncated pileup indel'):confidence.pileup_counts('.+9AC','A')

    def test_pileup_markers_and_case_preserve_allele_counts(self):
        counts,indels=confidence.pileup_counts('^].,AaCc$*#','A')
        self.assertEqual(dict(counts),{'A':4,'C':2,'other':2})
        self.assertEqual(indels,0)
        counts,indels=confidence.pileup_counts('^].,AaCc$*#+2TT','A')
        self.assertEqual(dict(counts),{'A':4,'C':2,'other':2})
        self.assertEqual(indels,1)

    def test_accepted_variant_takes_precedence_over_reference_repeat_rescue(self):
        Path('rescued.bed').write_text('ref\t9\t10\n')
        Path('variants.vcf').write_text(vcf(['ref\t10\t.\tA\tC\t100\tPASS\t.\tGT:AD:DP:GQ\t1:0,10:10:99']))
        mask,data=self.finish()
        self.assertEqual(mask[9],0)
        self.assertEqual(data['consensus_confidence_repeat_rescued_bases_preserved'],0)


if __name__=='__main__':unittest.main()
