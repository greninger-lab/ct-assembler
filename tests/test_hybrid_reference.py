#!/usr/bin/env python3
import csv
import gzip
import importlib.util
import json
import os
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('hybrid', ROOT / 'bin/hybrid_reference.py')
hybrid = importlib.util.module_from_spec(spec)
spec.loader.exec_module(hybrid)


def paf(query, reference, cs, qname='contig', qstart=0, qend=None, tstart=0, tend=None, strand='+', mapq=60):
    qend = len(query) if qend is None else qend
    tend = len(reference) if tend is None else tend
    return '\t'.join(map(str, [qname, len(query), qstart, qend, strand, 'ref', len(reference),
        tstart, tend, min(qend-qstart, tend-tstart), max(qend-qstart, tend-tstart), mapq])) + '\ttp:A:P\tcs:Z:' + cs


class HybridTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        previous = Path.cwd()
        os.chdir(tmp.name)
        self.addCleanup(os.chdir, previous)
        Path('selection.json').write_text(json.dumps(dict(sample='sample', assembly_reference='ref')))

    def build(self, reference, contigs, alignments, **kwargs):
        hybrid.write_fasta('ref.fa', {'ref': reference})
        hybrid.write_fasta('contigs.fa', contigs)
        Path('contigs.paf').write_text('\n'.join(alignments) + ('\n' if alignments else ''))
        args = dict(sample='sample', reference='ref.fa', contigs='contigs.fa', paf='contigs.paf',
                    selection='selection.json', min_mapq=20, min_identity=0, min_alignment=1, max_indel=10000)
        args.update(kwargs)
        hybrid.hybrid(SimpleNamespace(**args))
        return hybrid.read_fasta('sample.hybrid.fasta')['hybrid_sample'], json.loads(Path('sample.hybrid.json').read_text())

    def test_gapped_graft_retains_uncovered_reference(self):
        reference = 'GGAACCGGTTAACCTT'
        query = 'AATCGGAATTCC'
        result, metadata = self.build(reference, {'contig': query},
            [paf(query, reference, '=aa*ct=cgg+aa=tt-aa=cc', tstart=2, tend=14)])
        self.assertEqual(result, 'GG' + query + 'TT')
        self.assertEqual((metadata['hybrid_inserted_bases'], metadata['hybrid_deleted_bases']), (2, 2))
        self.assertEqual(metadata['hybrid_reference_gap_bases'], 4)
        segments = list(csv.DictReader(Path('sample.hybrid_segments.tsv').read_text().splitlines(), delimiter='\t'))
        self.assertEqual(segments[0]['source'], 'reference_gap')
        self.assertEqual(int(segments[-1]['hybrid_end']), len(result))

    def test_reverse_strand_and_query_clipping(self):
        reference = 'AACCGGTTAACC'
        forward = 'AATCGGAATTCC'
        query = 'GGG' + forward.translate(hybrid.COMPLEMENT)[::-1] + 'AAA'
        result, _ = self.build(reference, {'contig': query},
            [paf(query, reference, '=aa*ct=cgg+aa=tt-aa=cc', strand='-', qstart=3, qend=15)])
        self.assertEqual(result, forward)

    def test_conflicting_contigs_retain_reference_and_reject_indels(self):
        reference, query = 'AACCGGTTAACC', 'AATCGGAATTCC'
        result, metadata = self.build(reference, {'contig': query, 'other': reference},
            [paf(query, reference, '=aa*ct=cgg+aa=tt-aa=cc'),
             paf(reference, reference, '=' + reference.lower(), qname='other')])
        self.assertEqual(result, reference)
        self.assertEqual(metadata['hybrid_deleted_bases'], 0)
        self.assertEqual(metadata['hybrid_inserted_bases'], 0)
        self.assertEqual(metadata['hybrid_insertion_conflicts'], 1)

    def test_partial_deletion_conflict_rejects_entire_deletion(self):
        reference, query = 'AACCGGTTAACC', 'AATCGGAATTCC'
        result, metadata = self.build(reference, {'contig': query, 'other': 'A'},
            [paf(query, reference, '=aa*ct=cgg+aa=tt-aa=cc'),
             paf('A', reference, '=a', qname='other', tstart=8, tend=9)])
        self.assertEqual(result, 'AATCGGAATTAACC')
        self.assertEqual(metadata['hybrid_deleted_bases'], 0)

    def test_circular_origin_split(self):
        reference = 'AACCGGTTAACC'
        query = reference[6:] + reference[:6]
        result, _ = self.build(reference, {'contig': query},
            [paf(query, reference, '=ttaacc', qstart=0, qend=6, tstart=6, tend=12),
             paf(query, reference, '=aaccgg', qstart=6, qend=12, tstart=0, tend=6)])
        self.assertEqual(result, reference)

    def test_low_quality_and_oversized_indels_do_not_graft(self):
        reference, query = 'AACCGGTTAACC', 'AATCGGAATTCC'
        result, metadata = self.build(reference, {'contig': query},
            [paf(query, reference, '=aa*ct=cgg+aa=tt-aa=cc', mapq=0)])
        self.assertEqual(result, reference)
        self.assertEqual(metadata['hybrid_status'], 'REFERENCE_ONLY_NO_ACCEPTED_ALIGNMENTS')
        result, _ = self.build(reference, {'contig': query},
            [paf(query, reference, '=aa*ct=cgg+aa=tt-aa=cc')], max_indel=1)
        self.assertEqual(result, reference)

    def test_alignment_details_must_match_real_sequences(self):
        reference = 'AACCGGTTAACC'
        for cs in ['', '=aacaggt taacc', '=aacaggt taacc'.replace(' ', ''), ':13']:
            with self.assertRaises(ValueError):
                self.build(reference, {'contig': reference}, [paf(reference, reference, cs)])

    def test_selection_ties_and_low_evidence_fallback(self):
        hybrid.write_fasta('panel.fa', {'NC_000117.1': 'ACGT', 'NC_000999.1': 'TGCA'})
        hybrid.write_fasta('fallback.fa', {'NC_000117.1': 'ACGT'})
        args = SimpleNamespace(sample='sample', panel='panel.fa', fallback='fallback.fa', distances='distances.tsv',
                               max_distance=0.1, max_pvalue=1e-5, min_hashes=100)
        Path('distances.tsv').write_text('NC_000999.1\tquery\t0.001\t0\t500/1000\nNC_000117.1\tquery\t0.001\t0\t500/1000\n')
        hybrid.select(args)
        metadata = json.loads(Path('sample.selection.json').read_text())
        self.assertEqual(metadata['assembly_reference'], 'NC_000117.1')
        self.assertEqual(len(metadata['selection_ties']), 2)
        Path('distances.tsv').write_text('NC_000999.1\tquery\t0.001\t0\t5/1000\n')
        hybrid.select(args)
        self.assertEqual(json.loads(Path('sample.selection.json').read_text())['selection_status'],
                         'FALLBACK_INSUFFICIENT_KMER_EVIDENCE')

    def test_curated_default_snapshot(self):
        assets = ROOT / 'assets/reference'
        provenance = json.loads((assets / 'ct_refseq_high_confidence.provenance.json').read_text())
        import hashlib
        import csv
        for name, checksum in provenance['files'].items():
            self.assertEqual(hashlib.sha256((assets / name).read_bytes()).hexdigest(), checksum)
        records = hybrid.read_fasta(assets / 'ct_refseq_high_confidence.fasta.gz')
        original = hybrid.read_fasta(assets / 'ct_refseq_chromosomes.fasta.gz')
        self.assertEqual(len(records), 88)
        self.assertEqual(len(records), provenance['retained_chromosomes'])
        self.assertEqual(records['NC_000117.1'], hybrid.read_fasta(assets / 'NC_000117.1.fasta')['NC_000117.1'])
        self.assertTrue(all(set(sequence) <= set('ACGT') and sequence == original[name] for name, sequence in records.items()))
        with (assets / 'ct_refseq_high_confidence.manifest.tsv').open() as handle:
            rows = list(csv.DictReader(handle, delimiter='\t'))
        self.assertEqual({r['accession_version'] for r in rows if r['status'] == 'retained'}, set(records))
        for row in rows:
            if row['status'] == 'retained':
                self.assertEqual(row['assembly_level'], 'Complete Genome')
                self.assertEqual(row['latest_refseq'], 'True')
                self.assertEqual(row['assembly_species_taxid'], '813')
                self.assertEqual(row['ambiguous_bases'], '0')
                self.assertFalse(row['refseq_exclusion_reasons'] or row['assembly_anomalies'])
        self.assertIn('assets/reference/ct_refseq_high_confidence.fasta.gz', (ROOT / 'nextflow.config').read_text())

    def test_bundled_refseq_snapshot(self):
        assets = ROOT / 'assets/reference'
        provenance = json.loads((assets / 'ct_refseq_chromosomes.provenance.json').read_text())
        for name, checksum in provenance['files'].items():
            import hashlib
            self.assertEqual(hashlib.sha256((assets / name).read_bytes()).hexdigest(), checksum)
        records = hybrid.read_fasta(assets / 'ct_refseq_chromosomes.fasta.gz')
        self.assertEqual(len(records), provenance['retained_chromosomes'])
        self.assertIn('NC_000117.1', records)
        self.assertEqual(records['NC_000117.1'], hybrid.read_fasta(assets / 'NC_000117.1.fasta')['NC_000117.1'])
        self.assertTrue(all(len(sequence) >= 500000 for sequence in records.values()))


if __name__ == '__main__':
    unittest.main()
