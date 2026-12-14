"""Check strict reference curation and fail-closed Assembly metadata handling."""
import copy
import gzip
import json
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'bin'))
import update_ct_refseq_panel as panel


class PanelTests(unittest.TestCase):
    def fixture(self):
        names = ['NC_000117.1', 'NZ_CP000002.1', 'NZ_CP000003.1', 'NZ_CP000004.1',
                 'NZ_CP000005.1', 'NZ_CP000006.1', 'NZ_CP000007.1', 'NZ_CP000008.1']
        sequences = ['ACGT' * 125000, 'ACGT' * 124999 + 'ACGN']
        sequences += ['ACGT' * 124999 + ending for ending in ['AAAA', 'AAAC', 'AAAG', 'AAAT', 'AACA', 'AACC']]
        summary = {'result': {'uids': [str(i) for i in range(1, 9)]}}
        assemblies = {'result': {'uids': [str(i) for i in range(11, 18)]}}
        links = {'linksets': []}
        for i, accession in enumerate(names, 1):
            summary['result'][str(i)] = dict(accessionversion=accession, title='Chlamydia trachomatis chromosome, complete genome', slen=500000, taxid=813)
            links['linksets'].append({'ids': [str(i)], 'linksetdbs': [{'dbto': 'assembly', 'links': [str(i + 10)]}] if i < 8 else []})
            if i < 8:
                assemblies['result'][str(i + 10)] = dict(assemblyaccession=f'GCF_00000000{i}.1', assemblystatus='Complete Genome', speciestaxid=813, propertylist=['latest_refseq'], exclfromrefseq=[], anomalouslist=[])
        assemblies['result']['13']['assemblystatus'] = 'Chromosome'
        assemblies['result']['14']['propertylist'] = []
        assemblies['result']['15']['exclfromrefseq'] = ['contaminated']
        assemblies['result']['16']['anomalouslist'] = ['misassembled']
        assemblies['result']['17']['speciestaxid'] = 9606
        text = ''.join(f'>{name}\n{seq}\n' for name, seq in zip(names, sequences))
        return text, summary, {'esearchresult': {'count': '8'}}, links, assemblies

    def test_quality_filters(self):
        text, summary, search, links, assemblies = self.fixture()
        with tempfile.TemporaryDirectory() as out:
            result = panel.curate(text, summary, search, out, '2026-12-02', links, assemblies, '2026-12-07')
            self.assertEqual(result['retained_chromosomes'], 1)
            self.assertEqual(result['excluded_records'], 7)
            self.assertEqual(result['curation_date_utc'], '2026-12-07')
            with gzip.open(Path(out) / (panel.STEM + '.fasta.gz'), 'rt') as handle:
                self.assertEqual(list(panel.fasta_records(handle.read())), ['NC_000117.1'])
            import csv
            with (Path(out) / (panel.STEM + '.manifest.tsv')).open() as handle:
                rows = list(csv.DictReader(handle, delimiter='\t'))
            self.assertEqual([row['exclusion_reason'] for row in rows[1:]], [
                'ambiguous_bases', 'not_complete_genome_assembly', 'not_latest_refseq',
                'assembly_excluded_from_refseq', 'anomalous_assembly', 'not_Ct_assembly', 'missing_assembly_metadata'])
            for name, checksum in result['files'].items():
                self.assertEqual(panel.digest((Path(out) / name).read_bytes()), checksum)

    def test_fallback_must_be_retained(self):
        text, summary, search, links, assemblies = self.fixture()
        assemblies['result']['11']['assemblystatus'] = 'Chromosome'
        with tempfile.TemporaryDirectory() as out:
            with self.assertRaisesRegex(ValueError, 'missing NC_000117.1'):
                panel.curate(text, summary, search, out, '2026-12-02', links, assemblies)
            self.assertFalse(list(Path(out).iterdir()))

    def test_pooled_or_incomplete_links_rejected(self):
        _, _, _, links, assemblies = self.fixture()
        pooled = copy.deepcopy(links)
        pooled['linksets'][0]['ids'].append('2')
        with self.assertRaisesRegex(ValueError, 'separate Assembly links'):
            panel.assembly_index(pooled, assemblies)
        del assemblies['result']['11']
        with self.assertRaisesRegex(ValueError, 'Missing linked Assembly summary'):
            panel.assembly_index(links, assemblies)

    def test_repeated_ids_encoded_individually(self):
        from unittest.mock import patch, MagicMock
        response = MagicMock()
        response.__enter__.return_value.read.return_value = b'{}'
        with patch.object(panel.urllib.request, 'urlopen', return_value=response) as opened, patch.object(panel.time, 'sleep'):
            panel.fetch_assembly_links(['1', '2'])
        self.assertIn('id=1&id=2', opened.call_args[0][0])


if __name__ == '__main__':
    unittest.main()
