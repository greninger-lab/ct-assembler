import csv
import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation, BeforePosition

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'bin'))
spec=importlib.util.spec_from_file_location('curation',ROOT/'bin/update_ompa_panel.py')
c=importlib.util.module_from_spec(spec);spec.loader.exec_module(c)


class CurationTests(unittest.TestCase):
    def fixture(self):
        gene='ATG'+'GCT'*390+'TAA'
        record=SeqRecord(Seq('C'*20+str(Seq(gene).reverse_complement())+'C'*20),id='TEST001.1',description='Chlamydia trachomatis D/UW ompA gene')
        record.features=[SeqFeature(FeatureLocation(0,len(record)),type='source',qualifiers={'organism':['Chlamydia trachomatis'],'strain':['D/UW']}),
            SeqFeature(FeatureLocation(20,20+len(gene),strand=-1),type='CDS',qualifiers={'gene':['ompA'],'codon_start':['1']})]
        row=dict(accession_version=record.id,genovar='D',variant_label='D',cds_start_0based='',label_basis='source strain',source_url='https://example.test')
        return gene,record,row

    def test_reverse_CDS_is_extracted_without_flanking_sequence(self):
        gene,record,row=self.fixture()
        with tempfile.TemporaryDirectory() as out:
            c.curate([row],{record.id:record},out,'2026-12-03')
            fasta=(Path(out)/'ompa_references.fasta').read_text()
            self.assertEqual(fasta,'>D_TEST001.1\n'+gene+'\n')
            with (Path(out)/'ompa_manifest.tsv').open() as h:manifest=list(csv.DictReader(h,delimiter='\t'))
            self.assertEqual(manifest[0]['strand'],'-1')
            self.assertEqual(manifest[0]['length'],str(len(gene)))

    def test_partial_CDS_and_unreviewed_labels_are_rejected(self):
        gene,record,row=self.fixture()
        with tempfile.TemporaryDirectory() as out:
            record.features[1].location=FeatureLocation(BeforePosition(20),20+len(gene),strand=-1)
            with self.assertRaisesRegex(ValueError,'Partial'):c.curate([row],{record.id:record},out,'2026-12-03')
            row['genovar']='G'
            with self.assertRaisesRegex(ValueError,'Unreviewed mapping'):c.curate([row],{record.id:record},out,'2026-12-03')



class ReviewedLabelTests(CurationTests):
    def test_source_label_override_requires_publication_and_exact_sequence(self):
        gene,record,row=self.fixture();row.update(genovar='Da',variant_label='Da')
        with tempfile.TemporaryDirectory() as out:
            with self.assertRaisesRegex(ValueError,'absent'):c.curate([row],{record.id:record},out,'2026-12-09')
            row.update(genovar_evidence_url='https://pmc.ncbi.nlm.nih.gov/articles/PMC387550/',label_basis='Independent literature labels the source strain Da',genovar_evidence_sequence_sha256=c.sha(gene.encode()))
            c.curate([row],{record.id:record},out,'2026-12-09')
            self.assertTrue((Path(out)/'ompa_references.fasta').read_text().startswith('>Da_TEST001.1'))
            row['genovar_evidence_sequence_sha256']='incorrect'
            with self.assertRaisesRegex(ValueError,'checksum mismatch'):c.curate([row],{record.id:record},out,'2026-12-09')

if __name__=='__main__':unittest.main()
