#!/usr/bin/env python3
"""Pinned-container full-locus/read-support validation.

Uses reviewed GenBank anchors and independently sourced named RefSeq chromosomes,
with synthetic reads and controlled masking, mixtures and coverage failures.
"""
import argparse
import contextlib
import csv
import gzip
import importlib.util
import io
import json
import os
from pathlib import Path
import random
import subprocess
import tempfile
from types import SimpleNamespace

ROOT=Path(__file__).resolve().parents[1]


def module(name,path):
    spec=importlib.util.spec_from_file_location(name,path);result=importlib.util.module_from_spec(spec);spec.loader.exec_module(result);return result


ompa=module('ompa',ROOT/'bin/ompa_typing.py');reports=module('reports',ROOT/'bin/consensus_reports.py')


def put(path,value):
    path=Path(path)
    if not path.exists() or path.read_text()!=value:path.write_text(value)


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--workdir',type=Path)
    args=parser.parse_args();root=(args.workdir or Path(tempfile.mkdtemp(prefix='ct-ompa-validation-'))).resolve();root.mkdir(parents=True,exist_ok=True)
    refs,metadata,info=ompa.database(ROOT/'assets/typing');rng=random.Random(404)
    left=''.join(rng.choices('ACGT',k=2000));right=''.join(rng.choices('ACGT',k=2000))
    fixtures={id:dict(sequence=left+gene+right,gene=gene,start=2000,expected=metadata[id]['genovar'],status='EXACT_REFERENCE_MATCH') for id,gene in refs.items()}
    fixtures.update({id:dict(sequence=left+gene+right,gene=gene,start=2000,expected='',status='REFERENCE_LABEL_REVIEW_REQUIRED') for id,gene in info['quarantine_sequences'].items()})
    d=refs['D_DQ064284.1'];analysis=ompa.candidate(d,True,refs,metadata)
    fixtures['single_D']=dict(sequence=left+d+right,gene=d,start=2000,expected='D',status='EXACT_REFERENCE_MATCH',single=True)
    fixtures['reverse_D']=dict(sequence=(left+d+right).translate(ompa.COMPLEMENT)[::-1],gene=d,start=2000,expected='D',status='EXACT_REFERENCE_MATCH')
    variant=d[:150]+next(b for b in 'ACGT' if b!=d[150])+d[151:]
    fixtures['novel_D']=dict(sequence=left+variant+right,gene=variant,start=2000,expected='D',status='SUPPORTED_GENOVAR')
    fixtures['partial_D']=dict(sequence=left+d[:600]+right,gene=d[:600],start=2000,expected='',status='PARTIAL_LOCUS')
    sites={s['position'] for s in analysis['pair_diagnostics']['Da']}
    masked=''.join('N' if p in sites else b for p,b in enumerate(d))
    fixtures['masked_markers']=dict(sequence=left+masked+right,gene=d,start=2000,expected='',status=None)
    fixtures['marker_dropout']=dict(sequence=left+d+right,gene=d,start=2000,expected='',status='INSUFFICIENT_DIAGNOSTIC_READ_SUPPORT',dropout=sites)
    a=refs['A_DQ064279.1'];mosaic=a[:600]+d[600:]
    fixtures['mosaic']=dict(sequence=left+mosaic+right,gene=mosaic,start=2000,expected='',status='DIVERGENT_OR_RECOMBINANT_CANDIDATE')
    fixtures['negative']=dict(sequence=left+right,gene='',start=2000,expected='',status='NO_LOCUS')
    fixtures['all_N']=dict(sequence='N'*5000,gene='',start=2000,expected='',status='NO_CALLABLE_SEQUENCE')
    e=refs['E_DQ064286.1'];mix_sites={s['position'] for s in analysis['pair_diagnostics']['E'][:25]}
    mix_consensus=''.join('N' if p in mix_sites else b for p,b in enumerate(d))
    fixtures['mixed_D_E']=dict(sequence=left+mix_consensus+right,gene=d,start=2000,expected='',status='MIXED_GENOVAR_EVIDENCE',mixed=left+e+right)
    # Independent genome sequences/labels from the pinned RefSeq chromosome manifest.
    wanted={'NC_000117.1':'D','NC_007429.1':'A','NC_017431.1':'E','NC_017429.1':'G'}
    genomes={};name=None
    with gzip.open(ROOT/'assets/reference/ct_refseq_chromosomes.fasta.gz','rt') as h:
        for line in h:
            if line.startswith('>'):name=line[1:].split()[0]
            elif name in wanted:genomes[name]=genomes.get(name,'')+line.strip()
    pre=root/'genomes';pre.mkdir(exist_ok=True)
    for id,seq in genomes.items():put(pre/(id+'.fa'),'>'+id+'\n'+seq+'\n')
    subprocess.run(['docker','run','--rm','-v',str(pre)+':/data','-v',str(ROOT)+':/pipeline:ro','-w','/data',
        'quay.io/biocontainers/pymlst:2.3.2--pyhdfd78af_0','bash','-c',
        'for f in *.fa; do python3 /pipeline/bin/ompa_typing.py locate --sample "${f%.fa}" --consensus "$f" --database /pipeline/assets/typing || exit; done'],check=True)
    for id,seq in genomes.items():
        located=json.loads((pre/(id+'.ompa.location.json')).read_text())['location']
        if not located:raise ValueError('No recoverable ompA in named RefSeq validation genome: '+id)
        fixtures[id]=dict(sequence=seq,gene=located['sequence'],start=located['start'],expected=wanted[id],status=None,genome=True)
    settings=dict(annotation_enabled=False,annotation_min_coverage=90,min_final_called_fraction=.8,
        mlst_enabled=False,ct_typing_enabled=False,
        ct_typing_min_called_fraction=.8,mixed_detection_enabled=False,mixed_min_depth=10,mixed_min_af=.15,
        mixed_max_af=.85,mixed_min_strand_reads=2,mixed_het_threshold=50,ompa_typing_enabled=True,pipeline_version='3.8.0 validation')
    rows=[]
    for sample,fixture in fixtures.items():
        work=root/'fixtures'/sample;work.mkdir(parents=True,exist_ok=True)
        sequence=fixture['sequence'];put(work/'consensus.fa','>'+sample+'\n'+sequence+'\n')
        single=fixture.get('single',False);paths=[work/f'reads_{mate}.fastq.gz' for mate in range(1,2 if single else 3)]
        handles=[io.StringIO() for path in paths]
        try:
            for n in range(800):
                start=rng.randrange(max(0,fixture['start']-200),min(len(sequence)-350,fixture['start']+max(1,len(fixture['gene']))))
                if fixture.get('dropout') and any(start<=fixture['start']+p<start+150 or start+200<=fixture['start']+p<start+350 for p in fixture['dropout']):continue
                original=left+d+right if sample=='masked_markers' else fixture.get('mixed') if sample=='mixed_D_E' and n%3==0 else left+d+right if sample=='mixed_D_E' else sequence
                fragment=(original*2)[start:start+350]
                parts=[fragment[:150]] if single else [fragment[:150],fragment[-150:].translate(ompa.COMPLEMENT)[::-1]]
                for mate,(handle,read) in enumerate(zip(handles,parts),1):handle.write(f'@{sample}_{n}/{mate}\n{read}\n+\n'+('I'*len(read))+'\n')
        finally:
            for path,h in zip(paths,handles):
                value=h.getvalue()
                existing=gzip.open(path,'rt').read() if path.exists() else None
                if existing!=value:
                    with gzip.open(path,'wt') as output:output.write(value)
                h.close()
        rows.append([sample,str(work/'consensus.fa'),str(paths[0]),str(paths[1]) if not single else '',str(any(b in sequence for b in 'ACGT')).lower()])
        previous=Path.cwd();os.chdir(work)
        try:
            length=len(sequence)
            count=sum(sum(1 for _ in gzip.open(path,'rt'))//4 for path in paths)
            put(Path('reference.fai'),f'{sample}\t{length}\t0\t80\t81\n')
            for name in ['raw','trim']:put(Path(name+'.tsv'),'file\tnum_seqs\tsum_len\tQ30(%)\n'+f'reads\t{count}\t{count*150}\t100\n')
            put(Path('coverage.tsv'),'sample\tcontig\tlength\tmean_depth\tpercent_callable\tpercent_covered\n'+f'{sample}\t{sample}\t{length}\t20\t100\t100\n')
            put(Path('count'),str(count));put(Path('settings.json'),json.dumps(settings))
            with gzip.open('variants.vcf.gz','wt') as h:h.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
            with contextlib.redirect_stdout(io.StringIO()):reports.prepare(SimpleNamespace(sample=sample,consensus='consensus.fa',fai='reference.fai',raw_stats='raw.tsv',trim_stats='trim.tsv',coverage='coverage.tsv',aligned_count='count',final_count='count',settings='settings.json',variants='variants.vcf.gz',plasmid_report=None,plasmid_consensus=None))
        finally:os.chdir(previous)
    h=io.StringIO()
    writer=csv.writer(h);writer.writerow(['sample','consensus','fastq_1','fastq_2','called']);writer.writerows(rows)
    put(root/'samples.csv',h.getvalue())
    (root/'metadata.json').write_text(json.dumps(dict(samples=list(fixtures),settings=settings)))
    config='''executor.queueSize=4
process {
 withName: CONSENSUS_REPORTS { publishDir=[path:{ "${params.outdir}/reports" },mode:'copy'] }
}
'''
    (root/'test.config').write_text(config)
    command=['nextflow','-c',str(ROOT/'nextflow.config'),'-c',str(root/'test.config'),'run',str(ROOT/'tests/ompa_typing.nf'),
        '--input',str(root/'samples.csv'),'--fixtures',str(root/'fixtures'),'--metadata',str(root/'metadata.json'),
        '--database',str(ROOT/'assets/typing'),
        '--outdir',str(root/'results'),
        '--max_cpus','2','--max_memory','4.GB','-profile','docker','-ansi-log','false','-resume']
    with (root/'nextflow.log').open('w') as log:subprocess.run(command,cwd=root,stdout=log,stderr=subprocess.STDOUT,check=True)
    with (root/'results/reports/ompa_typing_summary.tsv').open() as h:actual={r['sample']:r for r in csv.DictReader(h,delimiter='\t')}
    assert set(actual)==set(fixtures)
    for sample,fixture in fixtures.items():
        row=actual[sample]
        assert row['ompa_genovar']==fixture['expected'],(sample,row,fixture['expected'])
        if fixture['status']:assert row['ompa_typing_status']==fixture['status'],(sample,row)
    validation=dict(samples=len(actual),anchors=len(refs),independent_refseq_genomes=wanted,
        passed=True,database=info,limitations='Synthetic read evidence and named reference genomes; not an independently validated clinical genovar assay. Novel references require manual label review.')
    (root/'validation.json').write_text(json.dumps(validation,indent=2)+'\n')
    print('PASS: full-CDS recovery, read-supported genovars, independent reference classification and conservative failure fixtures')
    print('Artifacts: '+str(root))


if __name__=='__main__':main()
