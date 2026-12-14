import importlib.util
import json
from pathlib import Path
import random
import shutil
import subprocess
import tempfile
import unittest

spec=importlib.util.spec_from_file_location('annotation',Path(__file__).parents[1]/'bin/annotation_mapping.py')
helper=importlib.util.module_from_spec(spec);spec.loader.exec_module(helper)
COMPLEMENT=str.maketrans('ACGT','TGCA')

def bam(path,sample,contig,sequence,records):
    sam=Path(str(path)+'.sam')
    header=f'@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:{contig}\tLN:{len(sequence)}\n@RG\tID:{sample}\tSM:{sample}\tPL:ILLUMINA\n'
    sam.write_text(header+''.join(records))
    subprocess.run(['samtools','view','-b','-o',str(path),str(sam)],check=True,capture_output=True)
    return path

def record(name,flag,contig,pos,seq,mate='*',matepos=0):
    return f'{name}\t{flag}\t{contig}\t{pos}\t60\t{len(seq)}M\t{mate}\t{matepos}\t0\t{seq}\t'+ 'I'*len(seq)+'\tRG:Z:sample\n'

@unittest.skipUnless(shutil.which('samtools') and shutil.which('bowtie2'),'native samtools and Bowtie2 required')
class MappingTests(unittest.TestCase):
    def setUp(self):
        temporary=tempfile.TemporaryDirectory();self.addCleanup(temporary.cleanup)
        self.root=Path(temporary.name);rng=random.Random(813)
        self.chromosome=''.join(rng.choices('ACGT',k=1600))
        self.plasmid=''.join(rng.choices('ACGT',k=800))

    def test_retained_pairs_singletons_plasmid_union_and_final_coordinates(self):
        chr_records=[record('pair',99,'hybrid_sample',501,self.chromosome[500:580],'=',801),
                     record('pair',147,'hybrid_sample',801,self.chromosome[800:880],'=',501),
                     record('single',0,'hybrid_sample',401,self.chromosome[400:480]),
                     record('orphan',73,'hybrid_sample',1001,self.chromosome[1000:1080]),
                     record('secondary',256,'hybrid_sample',201,self.chromosome[200:280]),
                     record('duplicate',1024,'hybrid_sample',201,self.chromosome[200:280])]
        chromosome=bam(self.root/'chromosome.bam','sample','hybrid_sample',self.chromosome,chr_records)
        p=record('plasmid_read',0,'plasmid',101,self.plasmid[100:180])
        first=bam(self.root/'plasmid1.bam','sample','plasmid',self.plasmid,[p])
        second=bam(self.root/'plasmid2.bam','sample','plasmid',self.plasmid,[record('plasmid_read',0,'plasmid',501,self.plasmid[100:180])])
        fasta=self.root/'annotation.fna';fasta.write_text('>sample\n'+self.chromosome[:300]+'GAC'+self.chromosome[300:]+'\n>sample_plasmid\n'+self.plasmid+'\n')
        result=helper.map_reads('sample',chromosome,[first,second],fasta,self.root/'out')
        self.assertEqual(result['extracted_read_ends'],5)
        self.assertEqual(result['paired_read_ends'],2)
        self.assertEqual(result['singleton_read_ends'],1)
        self.assertEqual(result['unpaired_read_ends'],2)
        self.assertEqual(result['duplicate_source_records_removed'],1)
        self.assertEqual([source['role'] for source in result['sources']],['chromosome','plasmid_linear','plasmid_rotated'])
        output=self.root/'out/sample.annotation.aligned.bam'
        reads=[line.split('\t') for line in subprocess.check_output(['samtools','view',str(output)],text=True).splitlines()]
        self.assertEqual(sorted(row[0] for row in reads),['orphan','pair','pair','plasmid_read','single'])
        pair=[row for row in reads if row[0]=='pair']
        self.assertEqual(sorted(int(row[3]) for row in pair),[504,804])
        self.assertTrue(any(int(row[1])&16 for row in pair))
        self.assertEqual({row[2] for row in reads if row[0]=='plasmid_read'},{'sample_plasmid'})
        header=subprocess.check_output(['samtools','view','-H',str(output)],text=True)
        self.assertIn('@SQ\tSN:sample\tLN:1603',header)
        self.assertIn('@SQ\tSN:sample_plasmid\tLN:800',header)

    def test_chromosome_only_ignores_unannotated_plasmid_sources(self):
        chr_bam=bam(self.root/'chromosome.bam','sample','hybrid_sample',self.chromosome,
                    [record('single',0,'hybrid_sample',201,self.chromosome[200:280])])
        fasta=self.root/'annotation.fna';fasta.write_text('>sample\n'+self.chromosome+'\n')
        result=helper.map_reads('sample',chr_bam,[self.root/'not_needed.bam'],fasta,self.root/'out')
        self.assertEqual(result['extracted_read_ends'],1)
        self.assertEqual(len(result['sources']),1)

    def test_zero_retained_reads_produce_valid_empty_bam(self):
        chr_bam=bam(self.root/'chromosome.bam','sample','hybrid_sample',self.chromosome,[])
        fasta=self.root/'annotation.fna';fasta.write_text('>sample\n'+self.chromosome+'\n')
        result=helper.map_reads('sample',chr_bam,[],fasta,self.root/'out')
        self.assertEqual(result['mapped_primary_alignments'],0)
        subprocess.run(['samtools','quickcheck',str(self.root/'out/sample.annotation.aligned.bam')],check=True)

    def test_plasmid_reads_survive_an_empty_chromosome_read_set(self):
        chr_bam=bam(self.root/'chromosome.bam','sample','hybrid_sample',self.chromosome,[])
        p_bam=bam(self.root/'plasmid.bam','sample','plasmid',self.plasmid,
                  [record('plasmid_read',0,'plasmid',101,self.plasmid[100:180])])
        fasta=self.root/'annotation.fna';fasta.write_text('>sample\n'+self.chromosome+'\n>sample_plasmid\n'+self.plasmid+'\n')
        result=helper.map_reads('sample',chr_bam,[p_bam],fasta,self.root/'out')
        self.assertEqual(result['extracted_read_ends'],1)
        reads=subprocess.check_output(['samtools','view',str(self.root/'out/sample.annotation.aligned.bam')],text=True)
        self.assertEqual(reads.split('\t')[2],'sample_plasmid')

    def test_missing_plasmid_source_and_wrong_sample_are_errors(self):
        fasta=self.root/'annotation.fna';fasta.write_text('>sample\n'+self.chromosome+'\n>sample_plasmid\n'+self.plasmid+'\n')
        with self.assertRaisesRegex(ValueError,'dedicated'):
            helper.map_reads('sample',self.root/'unneeded.bam',[],fasta,self.root/'out')
        chr_bam=bam(self.root/'chromosome.bam','other','hybrid_sample',self.chromosome,[])
        fasta.write_text('>sample\n'+self.chromosome+'\n')
        with self.assertRaisesRegex(ValueError,'sample'):
            helper.map_reads('sample',chr_bam,[],fasta,self.root/'out')

if __name__=='__main__':unittest.main()
