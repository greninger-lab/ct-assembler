#!/usr/bin/env python3
"""Offline curation tests, including exact circular deduplication and bundled provenance."""

import csv
import gzip
import importlib.util
import json
from pathlib import Path
import random
import tempfile
import unittest
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('update_panel', ROOT / 'bin/update_plasmid_panel.py')
panel = importlib.util.module_from_spec(spec)
spec.loader.exec_module(panel)


def fixture(records):
    root = ET.Element('GBSet')
    for accession, sequence, taxid in records:
        node = ET.SubElement(root, 'GBSeq')
        for name, value in dict(**{'accession-version': accession}, sequence=sequence,
            length=str(len(sequence)), organism='Other species' if taxid == 999 else 'Chlamydia trachomatis', topology='circular',
            definition='Chlamydia trachomatis plasmid pCT, complete sequence').items():
            ET.SubElement(node, 'GBSeq_' + name).text = value
        feature = ET.SubElement(ET.SubElement(node, 'GBSeq_feature-table'), 'GBFeature')
        ET.SubElement(feature, 'GBFeature_key').text = 'source'
        qual = ET.SubElement(ET.SubElement(feature, 'GBFeature_quals'), 'GBQualifier')
        ET.SubElement(qual, 'GBQualifier_name').text = 'db_xref'
        ET.SubElement(qual, 'GBQualifier_value').text = 'taxon:' + str(taxid)
    return ET.tostring(root)


class PanelTests(unittest.TestCase):
    def test_minimum_rotation_matches_brute_force(self):
        rng = random.Random(813)
        for size in range(1, 100):
            sequence = ''.join(rng.choices('ACGT', k=size))
            self.assertEqual(panel.minimum_rotation(sequence),
                min(sequence[i:] + sequence[:i] for i in range(size)))
        for sequence in ['AAAAAA', 'ATATAT', 'ACACAC', 'G']:
            self.assertEqual(panel.minimum_rotation(sequence),
                min(sequence[i:] + sequence[:i] for i in range(len(sequence))))

    def test_rotations_and_reverse_complements(self):
        sequence = 'ACCTGATAGG'
        reverse = sequence.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
        for strand in [sequence, reverse]:
            for offset in range(len(sequence)):
                self.assertEqual(panel.circular_key(sequence),
                    panel.circular_key(strand[offset:] + strand[:offset]))
        self.assertNotEqual(panel.circular_key(sequence), panel.circular_key(sequence[:-1]))
        self.assertNotEqual(panel.circular_key(sequence), panel.circular_key('TCCTGATAGG'))

    def test_curation_preserves_sequences_and_duplicate_links(self):
        xml = fixture([('AB000001.1', 'ACCTGATAGG', 813),
                       ('NC_000001.1', 'TAGGACCTGA', 813),
                       ('AB000002.1', 'ACCTGATAG', 813),
                       ('AB000003.1', 'TCCTGATAGG', 813),
                       ('AB000004.1', 'ACNT', 813),
                       ('AB000005.1', 'ACGT', 999)])
        with tempfile.TemporaryDirectory() as tmp:
            result = panel.build(xml, tmp, '2026-12-02')
            self.assertEqual((result['unique_sequences'], result['duplicate_records'],
                              result['excluded_records']), (3, 1, 2))
            rows = {r['accession_version']: r for r in csv.DictReader(
                (Path(tmp) / 'ct_plasmids_ncbi_unique.manifest.tsv').read_text().splitlines(), delimiter='\t')}
            self.assertEqual(rows['AB000001.1']['representative_accession'], 'NC_000001.1')
            fasta = (Path(tmp) / 'ct_plasmids_ncbi_unique.fasta').read_text()
            self.assertIn('>NC_000001.1 ', fasta)
            self.assertIn('\nTAGGACCTGA\n', fasta)
            self.assertNotIn('>AB000001.1 ', fasta)

    def test_invalid_response_cannot_replace_panel(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'ct_plasmids_ncbi_unique.fasta'
            path.write_text('existing panel')
            for xml in [b'<ERROR>bad response</ERROR>', fixture([('AB000001.1', 'NNNN', 813)]),
                        fixture([('AB000001.1', 'ACGT', 813)]).replace(b'<GBSeq_length>4', b'<GBSeq_length>5')]:
                with self.assertRaises(ValueError):
                    panel.build(xml, tmp, '2026-12-02')
                self.assertEqual(path.read_text(), 'existing panel')

    def test_bundled_archive_rebuild_and_checksums(self):
        assets = ROOT / 'assets/reference'
        stem = 'ct_plasmids_ncbi_unique'
        provenance = json.loads((assets / (stem + '.provenance.json')).read_text())
        for name, checksum in provenance['files'].items():
            self.assertEqual(panel.digest((assets / name).read_bytes()), checksum, name)
        # The pinned snapshot records the source used at download time.
        # A later tool-name rename must not rewrite that historical checksum.
        current_script_sha256 = panel.digest((ROOT / 'bin/update_plasmid_panel.py').read_bytes())
        xml = gzip.decompress((assets / (stem + '.source.xml.gz')).read_bytes())
        with tempfile.TemporaryDirectory() as tmp:
            panel.build(xml, tmp, provenance['download_date_utc'], provenance.get('esearch_response'))
            rebuilt = json.loads((Path(tmp) / (stem + '.provenance.json')).read_text())
            self.assertEqual(rebuilt.pop('script_sha256'), current_script_sha256)
            historical = dict(provenance)
            historical.pop('script_sha256')
            self.assertEqual(rebuilt, historical)
            for suffix in ['.fasta', '.manifest.tsv', '.source.xml.gz']:
                self.assertEqual((Path(tmp) / (stem + suffix)).read_bytes(),
                                 (assets / (stem + suffix)).read_bytes(), suffix)
        records = panel.parse_records(xml)
        eligible = [r for r in records if not r['exclusion_reason']]
        self.assertEqual(len({panel.circular_key(r['sequence']) for r in eligible}),
                         provenance['unique_sequences'])


if __name__ == '__main__':
    unittest.main()
