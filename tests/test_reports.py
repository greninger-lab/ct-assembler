import csv
import ast
import inspect
import gzip
import importlib.util
import io
import json
import os
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

spec = importlib.util.spec_from_file_location('reports', Path(__file__).parents[1] / 'bin/consensus_reports.py')
reports = importlib.util.module_from_spec(spec)
spec.loader.exec_module(reports)

SETTINGS = dict(annotation_enabled=True, annotation_min_coverage=90, min_final_called_fraction=0.8,
    ompa_typing_enabled=True, mlst_enabled=True, ct_typing_enabled=True,
    ct_typing_min_called_fraction=0.8, mixed_detection_enabled=True, mixed_min_depth=10,
    mixed_min_af=0.15, mixed_max_af=0.85, mixed_min_strand_reads=2, mixed_het_threshold=50,
    pipeline_version='test')


class ReportsTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        previous = Path.cwd()
        os.chdir(self.tmp.name)
        self.addCleanup(os.chdir, previous)

    def prepare(self, sequence, sample='sample', plasmid=None):
        Path('consensus.fa').write_text('>chromosome\n' + sequence + '\n')
        Path('ref.fai').write_text(f'chromosome\t{len(sequence)}\t0\t80\t81\n')
        for name in ['raw', 'trim']:
            Path(name+'.tsv').write_text('file\tnum_seqs\tsum_len\tQ30(%)\nreads\t20\t2000\t95\n')
        Path('coverage.tsv').write_text(f'sample\tcontig\tlength\tmean_depth\tpercent_callable\tpercent_covered\n{sample}\tchromosome\t{len(sequence)}\t10\t90\t99\n')
        Path('aligned.txt').write_text('20'); Path('final.txt').write_text('15')
        Path('settings.json').write_text(json.dumps(SETTINGS))
        with gzip.open('variants.vcf.gz', 'wt') as h:
            h.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchromosome\t5\t.\tA\tT\t50\tPASS\t.\n')
        args = SimpleNamespace(sample=sample, consensus='consensus.fa', fai='ref.fai', raw_stats='raw.tsv',
            trim_stats='trim.tsv', coverage='coverage.tsv', aligned_count='aligned.txt', final_count='final.txt',
            settings='settings.json', variants='variants.vcf.gz', plasmid_report=None, plasmid_consensus=None)
        if plasmid:
            data=dict(sample=sample,detection='detected',reference_length=100,consensus_non_N_fraction=1)
            if isinstance(plasmid,dict):data.update(plasmid)
            with Path('plasmid.tsv').open('w') as handle:
                writer=csv.DictWriter(handle,fieldnames=list(data),delimiter='\t')
                writer.writeheader();writer.writerow(data)
            Path('plasmid.fa').write_text('>plasmid_D\n'+'ACGT'*25+'\n')
            args.plasmid_report='plasmid.tsv'; args.plasmid_consensus='plasmid.fa'
        with patch('sys.stdout', io.StringIO()):
            reports.prepare(args)
        return json.loads(Path(sample+'.metrics.json').read_text())

    def test_final_summary_contains_only_pdf_fields(self):
        tree = ast.parse(inspect.getsource(reports.pdf_report))
        keys = {'row': set(), 'plasmid': set(), 'settings': set()}
        for node in ast.walk(tree):
            if isinstance(node, ast.Subscript) and isinstance(node.value, ast.Name):
                owner, key = node.value.id, node.slice
            elif (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
                  and node.func.attr == 'get' and isinstance(node.func.value, ast.Name)):
                owner, key = node.func.value.id, node.args[0]
            else:
                continue
            if owner in keys and isinstance(key, ast.Constant):
                keys[owner].add(key.value)
        expected = keys['row'] | {'plasmid_' + key for key in keys['plasmid']} | keys['settings']
        self.assertEqual(set(reports.PDF_SUMMARY_FIELDS), expected)
        self.assertEqual(len(reports.PDF_SUMMARY_FIELDS), len(expected))

    def test_n_bases_is_exact_and_adjacent_to_n_percent(self):
        for sequence, expected in [('ACGTNNRY', 2), ('ACGT', 0), ('NNNN', 4)]:
            with self.subTest(sequence=sequence):
                data=self.prepare(sequence)
                self.assertEqual(data['summary']['n_bases'], expected)
                self.assertEqual(data['summary']['n_percent'], 100*expected/len(sequence))
                manifest=dict(samples=['sample','missing'],settings=SETTINGS,
                    records=[dict(sample='sample',kind='metrics')], paths=['sample.metrics.json'])
                Path('manifest.json').write_text(json.dumps(manifest))
                with patch.object(reports,'pdf_report') as pdf:
                    reports.batch(SimpleNamespace(manifest='manifest.json'))
                self.assertEqual(pdf.call_args[0][0]['n_bases'], expected)
                for name in ['ct_assembler_summary.tsv','ct_assembler_all_samples_summary.tsv']:
                    with Path(name).open() as handle:
                        reader=csv.DictReader(handle,delimiter='\t')
                        rows={row['sample']:row for row in reader}
                        self.assertEqual(reader.fieldnames[reader.fieldnames.index('n_percent')-1], 'n_bases')
                    self.assertEqual(rows['sample']['n_bases'],str(expected))
                    self.assertEqual(rows['missing']['n_bases'],'')

    def test_assembly_failure_reason_reaches_pdf_and_final_summary(self):
        self.prepare('ACGT'*250)
        Path('assembly.json').write_text(json.dumps(dict(sample='sample', assembly_reference='NC_000117.1',
             denovo_status='REFERENCE_ONLY_ASSEMBLY_FAILED', denovo_reason='INVALID_KMER_COVERAGE_HISTOGRAM',
             denovo_contigs=0, hybrid_contig_bases=0)))
        manifest=dict(samples=['sample'],settings=SETTINGS,
             records=[dict(sample='sample',kind=k) for k in ['metrics','assembly']],
             paths=['sample.metrics.json','assembly.json'])
        Path('manifest.json').write_text(json.dumps(manifest))
        with patch.object(reports, 'pdf_report') as pdf:
            reports.batch(SimpleNamespace(manifest='manifest.json'))
        row=reports.rows('ct_assembler_summary.tsv')[0]
        self.assertEqual(row['denovo_status'], 'REFERENCE_ONLY_ASSEMBLY_FAILED')
        self.assertEqual(row['denovo_reason'], 'INVALID_KMER_COVERAGE_HISTOGRAM')
        self.assertEqual(pdf.call_args[0][0]['denovo_reason'], row['denovo_reason'])

    def test_final_summary_retains_samples_and_plasmid_pdf_evidence(self):
        self.prepare('ACGT'*250, sample='sample_A', plasmid=dict(
            reference_candidate='NC_012631.1', tied_candidates='NC_012631.1;NC_012632.1',
            breadth_1x=0, consensus_non_N_fraction=0.98))
        manifest=dict(samples=['sample_A','sample'], settings=SETTINGS,
            records=[dict(sample='sample_A',kind='metrics')], paths=['sample_A.metrics.json'])
        Path('manifest.json').write_text(json.dumps(manifest))
        with patch.object(reports, 'pdf_report'):
            reports.batch(SimpleNamespace(manifest='manifest.json'))
        data = reports.rows('ct_assembler_summary.tsv')
        self.assertEqual([row['sample'] for row in data], ['sample','sample_A'])
        self.assertEqual(data[0]['qc_status'], 'NOT_COMPLETED')
        self.assertEqual(data[0]['raw_reads'], '')
        self.assertEqual(data[0]['plasmid_breadth_1x'], '')
        self.assertEqual(data[1]['pipeline_version'], 'test')
        self.assertEqual(data[1]['plasmid_reference_candidate'], 'NC_012631.1')
        self.assertEqual(data[1]['plasmid_tied_candidates'], 'NC_012631.1;NC_012632.1')
        self.assertEqual(data[1]['plasmid_breadth_1x'], '0.00')
        self.assertEqual(data[1]['plasmid_consensus_non_N_fraction'], '0.98')
        self.assertNotIn('qc_reason', data[1])

    def test_decimal_formatting_preserves_counts_identifiers_and_precision(self):
        row=dict(sample='1.23456',pipeline_version='3.25.0',mlst_st='001',
                 mlst_database_version='2026.12',ompa_reference_variant='1.2345',n_bases=1234,
                 ref_mean_depth='12.345678',n_percent=0.123456,ct_ani=100,
                 ct_mash_distance=0.0000123,ompa_callable_fraction='',mixed_mean_af=None)
        formatted=reports.format_summary_row(row)
        self.assertEqual(formatted['ref_mean_depth'],'12.35')
        self.assertEqual(formatted['n_percent'],'0.12')
        self.assertEqual(formatted['ct_ani'],'100.00')
        self.assertEqual(formatted['ct_mash_distance'],'0.00')
        for field in ['sample','pipeline_version','mlst_st','mlst_database_version','ompa_reference_variant',
                      'n_bases','ompa_callable_fraction','mixed_mean_af']:
            self.assertEqual(formatted[field],row[field])
        self.assertEqual(row['ref_mean_depth'],'12.345678')
        self.assertEqual(row['ct_mash_distance'],0.0000123)

    def test_summary_exports_round_decimals_but_json_and_pdf_keep_precision(self):
        self.prepare('ACGT'*250,plasmid=dict(breadth_1x='0.987654',consensus_non_N_fraction='0.998765',
                    mean_depth='123.456789',reference_candidate='NC_012631.1'))
        metrics=json.loads(Path('sample.metrics.json').read_text())
        metrics['summary'].update(ref_mean_depth=12.345678,raw_q30_percent=95.123456,n_percent=0.123456)
        Path('sample.metrics.json').write_text(json.dumps(metrics))
        manifest=dict(samples=['sample'],settings=SETTINGS,
             records=[dict(sample='sample',kind='metrics')],paths=['sample.metrics.json'])
        Path('manifest.json').write_text(json.dumps(manifest))
        with patch.object(reports,'pdf_report') as pdf:
            reports.batch(SimpleNamespace(manifest='manifest.json'))
        for name,delimiter in [('ct_assembler_summary.tsv','\t'),('ct_assembler_all_samples_summary.tsv','\t'),
                               ('ct_assembler_all_samples_summary.csv',',')]:
            with Path(name).open() as handle:
                row=list(csv.DictReader(handle,delimiter=delimiter))[0]
            self.assertEqual(row['ref_mean_depth'],'12.35')
            self.assertEqual(row['raw_q30_percent'],'95.12')
            self.assertEqual(row['n_percent'],'0.12')
            self.assertEqual(row['raw_reads'],'20')
        row=reports.rows('plasmid_summary.tsv')[0]
        self.assertEqual(row['mean_depth'],'123.46')
        self.assertEqual(row['breadth_1x'],'0.99')
        self.assertEqual(row['consensus_non_N_fraction'],'1.00')
        self.assertEqual(row['reference_candidate'],'NC_012631.1')
        row=json.loads(Path('sample.summary.json').read_text())
        self.assertEqual(row['ref_mean_depth'],12.345678)
        self.assertEqual(pdf.call_args[0][0]['n_percent'],0.123456)
        self.assertEqual(pdf.call_args[0][1]['breadth_1x'],'0.987654')

    def test_circular_and_deletion_recovery_reach_summary(self):
        self.prepare('ACGT'*250)
        data=dict(sample='sample',consensus_confidence_status='COMPLETE',circular_recovered_bases=7,
            circular_recovery_status='COMPLETE',deletion_resolved_mask_bases=3,deletion_resolved_variants=1)
        Path('recovery.json').write_text(json.dumps(data))
        manifest=dict(samples=['sample'],settings=SETTINGS,
            records=[dict(sample='sample',kind=k) for k in ['metrics','consensus_confidence']],
            paths=['sample.metrics.json','recovery.json'])
        Path('manifest.json').write_text(json.dumps(manifest))
        with patch.object(reports,'pdf_report'):
            reports.batch(SimpleNamespace(manifest='manifest.json'))
        row=reports.rows('ct_assembler_all_samples_summary.tsv')[0]
        self.assertEqual(row['circular_recovered_bases'],'7')
        self.assertEqual(row['deletion_resolved_mask_bases'],'3')
        self.assertEqual(row['deletion_resolved_variants'],'1')

    def test_tandem_repeat_recovery_counts_reach_batch_summary(self):
        self.prepare('ACGT'*250)
        gaps=dict(sample='sample',gap_fill_status='COMPLETE',gap_filled_reference_repeat_bases=100,
            gap_filled_tandem_repeat_bases=80,gap_fill_tandem_repeat_candidates=90)
        Path('gap.json').write_text(json.dumps(gaps))
        manifest=dict(samples=['sample'],settings=SETTINGS,
            records=[dict(sample='sample',kind=k) for k in ['metrics','gapfill']],
            paths=['sample.metrics.json','gap.json'])
        Path('manifest.json').write_text(json.dumps(manifest))
        with patch.object(reports,'pdf_report'):
            reports.batch(SimpleNamespace(manifest='manifest.json'))
        row=reports.rows('ct_assembler_all_samples_summary.tsv')[0]
        self.assertEqual(row['gap_filled_reference_repeat_bases'],'100')
        self.assertEqual(row['gap_filled_tandem_repeat_bases'],'80')
        self.assertEqual(row['gap_fill_tandem_repeat_candidates'],'90')

    def test_plasmid_st_is_separate_and_merged_into_batch_reports(self):
        self.prepare('ACGT'*250,plasmid=True)
        typing=dict.fromkeys(reports.PLASMID_MLST_FIELDS, '')
        typing.update(sample='sample',plasmid_mlst_st='2',plasmid_mlst_status='ASSIGNED',
                      plasmid_mlst_loci_exact=8,plasmid_mlst_loci_complete=8)
        Path('pmlst.json').write_text(json.dumps(dict(sample='sample',summary=typing)))
        manifest=dict(samples=['sample'],settings=dict(SETTINGS,plasmid_mlst_enabled=True),
            records=[dict(sample='sample',kind=k) for k in ['metrics','plasmid_mlst']],
            paths=['sample.metrics.json','pmlst.json'])
        Path('manifest.json').write_text(json.dumps(manifest))
        with patch.object(reports,'pdf_report'):
            reports.batch(SimpleNamespace(manifest='manifest.json'))
        for path in ['ct_assembler_all_samples_summary.tsv','plasmid_summary.tsv','plasmid_mlst_summary.tsv']:
            row=reports.rows(path)[0]
            self.assertEqual(row['plasmid_mlst_st'],'2')
            self.assertEqual(row['plasmid_mlst_status'],'ASSIGNED')
        row=json.loads(Path('sample.summary.json').read_text())
        self.assertEqual(row['mlst_st'],'')
        self.assertEqual(row['genotype'],'')
        typing['sample']='different';Path('pmlst.json').write_text(json.dumps(dict(sample='sample',summary=typing)))
        with self.assertRaisesRegex(ValueError,'Plasmid MLST sample'):
            reports.batch(SimpleNamespace(manifest='manifest.json'))

    def test_enabled_missing_typing_is_not_completed(self):
        self.prepare('ACGT'*250)
        manifest=dict(samples=['sample'],settings=dict(SETTINGS,plasmid_mlst_enabled=True),records=[],paths=[])
        Path('manifest.json').write_text(json.dumps(manifest))
        with patch.object(reports,'pdf_report'):
            reports.batch(SimpleNamespace(manifest='manifest.json'))
        self.assertEqual(reports.rows('plasmid_mlst_summary.tsv')[0]['plasmid_mlst_status'],'NOT_COMPLETED')

    def test_read_filter_counts_are_separate_from_mapped_reads(self):
        self.prepare('ACGT'*250)
        summary=dict(host_removal_status='COMPLETE',host_filtered_reads=10,host_removed_reads=10,
            taxon_extraction_status='COMPLETE',taxon_extraction_taxid=813,
            taxon_extraction_include_parents=False,assembly_input_reads=4,scrubbed_reads=4)
        Path('filter.json').write_text(json.dumps(dict(sample='sample',summary=summary)))
        manifest=dict(samples=['sample'],settings=SETTINGS,
            records=[dict(sample='sample',kind=k) for k in ['metrics','read_filter']],
            paths=['sample.metrics.json','filter.json'])
        Path('manifest.json').write_text(json.dumps(manifest))
        with patch.object(reports,'pdf_report'):
            reports.batch(SimpleNamespace(manifest='manifest.json'))
        row=reports.rows('ct_assembler_all_samples_summary.tsv')[0]
        self.assertEqual(row['raw_reads'],'20')
        self.assertEqual(row['host_removed_reads'],'10')
        self.assertEqual(row['scrubbed_reads'],'4')
        self.assertEqual(row['analysis_reads'],'15')
        self.assertEqual(reports.rows('read_filtering_summary.tsv')[0]['taxon_extraction_taxid'],'813')
        Path('filter.json').write_text(json.dumps(dict(sample='wrong',summary=summary)))
        with self.assertRaisesRegex(ValueError,'Read filtering sample'):
            reports.batch(SimpleNamespace(manifest='manifest.json'))

    def test_primary_genotype_uses_only_verified_ompA_assignment(self):
        base=self.prepare('ACGT'*250)
        base['summary'].update(genotype='D',genotype_status='TYPED')
        Path('sample.metrics.json').write_text(json.dumps(base))
        summary=dict.fromkeys(reports.OMPA_FIELDS,'')
        summary.update(sample='sample',ompa_typing_status='INSUFFICIENT_DIAGNOSTIC_READ_SUPPORT',
                       ompa_genovar='',ompa_candidate_genovar='D',ompa_read_support_status='INSUFFICIENT')
        Path('ompa.json').write_text(json.dumps(dict(sample='sample',summary=summary)))
        manifest=dict(samples=['sample'],settings=SETTINGS,
            records=[dict(sample='sample',kind=k) for k in ['metrics','ompa_robust']],
            paths=['sample.metrics.json','ompa.json'])
        Path('manifest.json').write_text(json.dumps(manifest))
        with patch.object(reports,'pdf_report'):reports.batch(SimpleNamespace(manifest='manifest.json'))
        row=reports.rows('ompa_typing_summary.tsv')[0]
        self.assertEqual(row['genotype'],'')
        self.assertEqual(row['ompa_genovar'],'')
        self.assertEqual(row['ompa_candidate_genovar'],'D')
        self.assertNotIn('ompa_legacy_comparison',row)
        summary.update(ompa_genovar='Da',ompa_typing_status='SUPPORTED_GENOVAR',ompa_identity_percent=99.8,ompa_callable_fraction=1.0)
        Path('ompa.json').write_text(json.dumps(dict(sample='sample',summary=summary)))
        with patch.object(reports,'pdf_report'):reports.batch(SimpleNamespace(manifest='manifest.json'))
        self.assertEqual(reports.rows('ompa_typing_summary.tsv')[0]['genotype'],'Da')
        summary['sample']='wrong';Path('ompa.json').write_text(json.dumps(dict(sample='sample',summary=summary)))
        with self.assertRaisesRegex(ValueError,'Robust ompA sample'):
            reports.batch(SimpleNamespace(manifest='manifest.json'))

    def test_chromosome_mlst_is_independent_and_has_provenance(self):
        self.prepare('ACGT'*250)
        summary=dict(sample='sample',mlst_st='ST12',mlst_chlamydiales_st='ST3',mlst_status='ASSIGNED',mlst_chlamydiales_status='ASSIGNED',mlst_database_version='2026-12-09; authenticated API snapshot',mlst_database_sha256='cthash',mlst_chlamydiales_database_sha256='otherhash')
        Path('mlst.json').write_text(json.dumps(dict(sample='sample',summary=summary)))
        manifest=dict(samples=['sample'],settings=SETTINGS,records=[dict(sample='sample',kind=k) for k in ['metrics','chromosome_mlst']],paths=['sample.metrics.json','mlst.json'])
        Path('manifest.json').write_text(json.dumps(manifest))
        with patch.object(reports,'pdf_report'):reports.batch(SimpleNamespace(manifest='manifest.json'))
        row=reports.rows('mlst_summary.tsv')[0]
        self.assertEqual(row['mlst_st'],'ST12');self.assertEqual(row['mlst_status'],'ASSIGNED');self.assertEqual(row['mlst_database_sha256'],'cthash')
        self.assertEqual(reports.rows('typing_summary.tsv')[0]['genotype'],'')
        summary['sample']='wrong';Path('mlst.json').write_text(json.dumps(dict(sample='sample',summary=summary)))
        with self.assertRaisesRegex(ValueError,'Chromosome MLST sample'):reports.batch(SimpleNamespace(manifest='manifest.json'))

    def test_reference_length_does_not_make_all_N_consensus_annotation_eligible(self):
        result = self.prepare('N'*1000)
        self.assertEqual(result['summary']['n50'], 1000)
        self.assertEqual(result['summary']['called_block_n50'], 0)
        self.assertEqual(result['summary']['called_genome_percent'], 0)
        self.assertEqual(result['summary']['gc_percent'], '')
        self.assertEqual(result['summary']['annotation_status'], 'SKIPPED_LOW_CALLED_FRACTION')
        self.assertFalse(Path('annotation.fasta').exists())

    def test_supported_plasmid_is_included_and_counts_have_correct_meaning(self):
        result = self.prepare('ACGT'*250, plasmid=True)
        self.assertEqual(reports.fasta('annotation.fasta'), {'sample':'ACGT'*250,'sample_plasmid':'ACGT'*25})
        self.assertEqual(result['annotation_contigs'], ['sample','sample_plasmid'])
        self.assertEqual(result['annotation_name_map'], {'sample':'chromosome','sample_plasmid':'plasmid_D'})

    def test_ambiguous_plasmid_identification_is_reported_without_blocking_annotation(self):
        result=self.prepare('ACGT'*250,plasmid=dict(identification_status='AMBIGUOUS_WITHIN_PANEL',
            compatible_candidates='A;B',diagnostic_positions_callable=2,mapped_fragments=40,
            circular_junction_reads=5,circular_junction_fragments=3,circular_mapping='two_linearizations'))
        row=result['summary']
        self.assertEqual(row['plasmid_identification_status'],'AMBIGUOUS_WITHIN_PANEL')
        self.assertEqual(row['plasmid_compatible_candidates'],'A;B')
        self.assertEqual(row['plasmid_junction_reads'],'5')
        self.assertEqual(result['annotation_contigs'],['sample','sample_plasmid'])
        self.assertEqual(result['summary']['analysis_reads'], 15)
        self.assertEqual(result['summary']['raw_reads'], 20)
        self.assertEqual(result['summary']['gc_percent'], 50)

    def test_multiple_annotation_sequences_get_unique_sample_based_names(self):
        named, name_map = reports.sample_annotation_records('CHIR_019C',
            {'refA':'ACGT','refB':'TGCA'}, {'plasmid_D':'AAAA','plasmid_E':'CCCC'})
        self.assertEqual(list(named), ['CHIR_019C_chromosome_1','CHIR_019C_chromosome_2','CHIR_019C_plasmid_1','CHIR_019C_plasmid_2'])
        self.assertEqual(list(named.values()), ['ACGT','TGCA','AAAA','CCCC'])
        self.assertEqual(name_map['CHIR_019C_chromosome_1'],'refA')

    def test_bakta_RNA_types_and_consensus_names_are_verified(self):
        Path('bakta.json').write_text(json.dumps({'sequences':[{'id':'CHIR_019C'}], 'features':[
            {'type':'cds','hypothetical':True},{'type':'tRNA'},{'type':'rRNA'}]}))
        row={field:'' for field in reports.FIELDS}
        reports.annotation(row,'bakta.json',['CHIR_019C'])
        self.assertEqual((row['annotation_cds'],row['annotation_trna'],row['annotation_rrna']), (1,1,1))
        with self.assertRaisesRegex(ValueError,'identifiers differ'):
            reports.annotation(row,'bakta.json',['renamed'])

    def test_mixed_evidence_requires_both_strands_and_handles_missing_counts(self):
        Path('mixed.tsv').write_text('chromosome\t1\tA\tC\t20\t10,10\t5,5\t5,5\n'
            'chromosome\t2\tA\tC\t20\t10,10\t5,0\t5,10\n'
            'chromosome\t3\tA\tC\t20\t.\t.\t.\n')
        row={field:'' for field in reports.FIELDS}
        sites=reports.mixed(row,'mixed.tsv',SETTINGS)
        self.assertEqual(len(sites),1)
        self.assertEqual(row['mixed_mean_af'],0.5)

    def test_all_samples_remain_and_prefixes_are_exact(self):
        self.prepare('ACGT'*250, sample='sample_A')
        manifest=dict(samples=['sample','sample_A'], settings=SETTINGS,
            records=[dict(sample='sample_A',kind='metrics')], paths=['sample_A.metrics.json'])
        Path('manifest.json').write_text(json.dumps(manifest))
        with patch.object(reports,'pdf_report'):
            reports.batch(SimpleNamespace(manifest='manifest.json'))
        with Path('ct_assembler_all_samples_summary.csv').open() as h:
            data={row['sample']:row for row in csv.DictReader(h)}
        with Path('ct_assembler_all_samples_summary.tsv').open() as h:
            reader=csv.DictReader(h, delimiter='\t')
            tsv_data={row['sample']:row for row in reader}
        self.assertEqual(reader.fieldnames,reports.FIELDS)
        self.assertEqual(tsv_data,data)
        self.assertEqual(data['sample']['qc_status'],'NOT_COMPLETED')
        self.assertEqual(data['sample_A']['raw_reads'],'20')
        self.assertEqual(data['sample']['raw_reads'],'')
        self.assertEqual(data['sample_A']['denovo_status'],'DISABLED')
        manifest['records']*=2; manifest['paths']*=2
        Path('manifest.json').write_text(json.dumps(manifest))
        with self.assertRaisesRegex(ValueError,'Duplicate metrics'):
            reports.batch(SimpleNamespace(manifest='manifest.json'))

    def test_hybrid_reference_and_common_variant_metadata_are_separate(self):
        self.prepare('ACGT'*250)
        Path('assembly.json').write_text(json.dumps(dict(sample='sample', assembly_reference='NC_000999.1',
            denovo_status='ASSEMBLED', hybrid_contig_bases=800, hybrid_reference_gap_bases=200,
            selection_query_source='ct_extracted', selection_best_candidate='NC_000999.1',
            selection_best_distance=0.001, selection_rejection_reasons='',
            selection_assembly_support='BROAD_CONTIG_SUPPORT', selection_contig_supported_fraction=0.8)))
        Path('variant.json').write_text(json.dumps(dict(sample='sample', variant_callable_percent=0,
            variant_status='NO_CALLABLE_SEQUENCE', variant_mapped_reads=0)))
        manifest = dict(samples=['sample'], settings=SETTINGS,
            records=[dict(sample='sample',kind=kind) for kind in ['metrics','assembly','variant_metrics']],
            paths=['sample.metrics.json','assembly.json','variant.json'])
        Path('manifest.json').write_text(json.dumps(manifest))
        with patch.object(reports,'pdf_report'):
            reports.batch(SimpleNamespace(manifest='manifest.json'))
        row=json.loads(Path('sample.summary.json').read_text())
        self.assertEqual(row['qc_status'],'PASS')
        self.assertEqual(row['variant_status'],'NO_CALLABLE_SEQUENCE')
        self.assertEqual(row['assembly_reference'],'NC_000999.1')
        self.assertEqual(row['selection_query_source'],'ct_extracted')
        self.assertEqual(row['selection_best_candidate'],'NC_000999.1')
        self.assertEqual(row['selection_assembly_support'],'BROAD_CONTIG_SUPPORT')
        self.assertEqual(row['selection_contig_supported_fraction'],0.8)
        with Path('ct_assembler_all_samples_summary.tsv').open() as handle:
            summary=list(csv.DictReader(handle,delimiter='\t'))
        self.assertEqual(summary[0]['selection_query_source'],'ct_extracted')
        self.assertEqual(row['assembly_method'],'hybrid-reference')
        self.assertEqual(row['denovo_status'],'ASSEMBLED')

    def test_consensus_confidence_reaches_sample_and_batch_summaries(self):
        self.prepare('ACGT'*250)
        Path('confidence.json').write_text(json.dumps(dict(sample='sample',
            consensus_confidence_status='COMPLETE',consensus_confidence_added_mask_bases=14,
            consensus_confidence_masked_low_gq=7,consensus_confidence_masked_allele_conflict=7,
            consensus_confidence_repeat_rescued_bases_preserved=100,
            consensus_confidence_min_gq=20,consensus_confidence_min_fraction=0.8)))
        manifest=dict(samples=['sample'],settings=dict(SETTINGS,consensus_confidence_enabled=True),
            records=[dict(sample='sample',kind='metrics'),dict(sample='sample',kind='consensus_confidence')],
            paths=['sample.metrics.json','confidence.json'])
        Path('manifest.json').write_text(json.dumps(manifest))
        with patch.object(reports,'pdf_report'):
            reports.batch(SimpleNamespace(manifest='manifest.json'))
        row=json.loads(Path('sample.summary.json').read_text())
        self.assertEqual(row['consensus_confidence_status'],'COMPLETE')
        self.assertEqual(row['consensus_confidence_added_mask_bases'],14)
        self.assertEqual(row['consensus_confidence_repeat_rescued_bases_preserved'],100)
        with Path('ct_assembler_all_samples_summary.tsv').open() as handle:
            rows=list(csv.DictReader(handle,delimiter='\t'))
        self.assertEqual(rows[0]['consensus_confidence_masked_allele_conflict'],'7')
        Path('confidence.json').write_text(json.dumps(dict(sample='wrong')))
        with patch.object(reports,'pdf_report'):
            with self.assertRaisesRegex(ValueError,'Consensus confidence sample differs'):
                reports.batch(SimpleNamespace(manifest='manifest.json'))

    def test_variant_callability_does_not_assume_empty_vcf_is_reference(self):
        Path('coverage.tsv').write_text('sample\tcontig\tlength\tmean_depth\tpercent_callable\tpercent_covered\n'
            'sample\tNC_000117.1\t1000\t0\t0\t0\n')
        Path('reads.txt').write_text('0')
        reports.variant_metrics(SimpleNamespace(sample='sample', coverage='coverage.tsv', mapped_count='reads.txt', min_callable=0.8))
        row=json.loads(Path('sample.variant_metrics.json').read_text())
        self.assertEqual(row['variant_status'],'NO_CALLABLE_SEQUENCE')
        self.assertEqual(row['variant_mapped_reads'],0)

    def test_gap_fill_counts_are_separate_from_strict_mapping_coverage(self):
        self.prepare('ACGT'*250)
        Path('gapfill.json').write_text(json.dumps(dict(sample='sample', gap_fill_status='COMPLETE',
            gap_filled_bases=100, gap_filled_repeat_bases=100, gap_filled_reference_repeat_bases=60,
            gap_fill_reference_repeat_candidates=70, gap_filled_unique_bases=0,
            gap_fill_remaining_masked_bases=10)))
        manifest=dict(samples=['sample'],settings=SETTINGS,
            records=[dict(sample='sample',kind='metrics'),dict(sample='sample',kind='gapfill')],
            paths=['sample.metrics.json','gapfill.json'])
        Path('manifest.json').write_text(json.dumps(manifest))
        with patch.object(reports,'pdf_report'):
            reports.batch(SimpleNamespace(manifest='manifest.json'))
        row=json.loads(Path('sample.summary.json').read_text())
        self.assertEqual(row['gap_filled_repeat_bases'],100)
        self.assertEqual(row['gap_filled_reference_repeat_bases'],60)
        self.assertEqual(row['gap_fill_reference_repeat_candidates'],70)
        self.assertEqual(row['ref_callable_percent'],90)
        self.assertEqual(row['gap_fill_status'],'COMPLETE')

    def test_orientation_metadata_preserves_variant_coordinate_reference(self):
        self.prepare('ACGT'*250)
        Path('orientation.json').write_text(json.dumps(dict(sample='sample',orientation_status='REFERENCE_ORIENTED',
            orientation_reference='NC_000117.1',orientation_input_strand='-',orientation_rotation=100,
            orientation_reference_start=1,orientation_alignment_fraction=0.99)))
        manifest=dict(samples=['sample'],settings=SETTINGS,
            records=[dict(sample='sample',kind='metrics'),dict(sample='sample',kind='orientation')],
            paths=['sample.metrics.json','orientation.json'])
        Path('manifest.json').write_text(json.dumps(manifest))
        with patch.object(reports,'pdf_report'):
            reports.batch(SimpleNamespace(manifest='manifest.json'))
        row=json.loads(Path('sample.summary.json').read_text())
        self.assertEqual(row['orientation_rotation'],100)
        self.assertEqual(row['orientation_reference'],'NC_000117.1')
        self.assertEqual(row['total_length'],1000)


if __name__ == '__main__':
    unittest.main()
