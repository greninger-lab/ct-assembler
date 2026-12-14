#!/usr/bin/env python3
"""Docker/Nextflow scheme-40 and PDF integration using an authentic local database.

Pass --database FILE (claMLST SQLite) and optionally --snapshot-manifest FILE.
The database is mounted read-only at a path unavailable to the launcher.
This test validates typing/reporting, not read mapping or clinical sensitivity.
"""
import argparse
import collections
import contextlib
import csv
import hashlib
import gzip
import importlib.util
import io
import json
import os
from pathlib import Path
import shutil
import sqlite3
import subprocess
import tempfile
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('reports', ROOT/'bin/consensus_reports.py')
reports = importlib.util.module_from_spec(spec); spec.loader.exec_module(reports)
LOCI = [f'CHLAM{x:04d}' for x in range(895,903)]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def fasta(path):
    result = {}; name = None
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            name = line[1:].split()[0]; result[name] = ''
        elif line.strip(): result[name] += line.strip().upper()
    return result


def reverse(sequence):
    return sequence.translate(str.maketrans('ACGTN','TGCAN'))[::-1]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--database',type=Path,required=True)
    parser.add_argument('--snapshot-manifest',type=Path)
    parser.add_argument('--workdir',type=Path)
    args=parser.parse_args()
    database=args.database.resolve();before=sha(database)
    root=(args.workdir or Path(tempfile.mkdtemp(prefix='ct-pmlst-integration-'))).resolve()
    root.mkdir(parents=True,exist_ok=True)
    if args.snapshot_manifest: shutil.copyfile(args.snapshot_manifest,root/'public_snapshot.json')
    with sqlite3.connect(database.as_uri()+'?mode=ro',uri=True) as db:
        alleles={g:{} for g in LOCI};profiles={}
        for g,i,s in db.execute('SELECT gene,allele,sequence FROM sequences'):
            alleles[g.upper()][int(i)]=s.upper()
        for st,g,i in db.execute('SELECT st,gene,allele FROM mlst'):
            profiles.setdefault(int(st),{})[g.upper()]=int(i)
    panel=fasta(ROOT/'assets/reference/ct_plasmids_ncbi_unique.fasta')
    base=panel['NC_012631.1']
    fixtures={name:(seq,'detected') for name,seq in panel.items()}
    fixtures.update(rotated=(base[500:]+base[:500],'detected'),
        reverse_rotated=(reverse(base[500:]+base[:500]),'detected'),
        weak=(base,'insufficient_evidence'),negative=('N'*len(base),'not_detected'),
        all_N=('N'*len(base),'detected'))
    pos=base.index(alleles[LOCI[0]][5])+100
    fixtures['masked']=(base[:pos]+'N'*20+base[pos+20:],'detected')
    replacement=next(b for b in 'ACGT' if b!=base[pos])
    fixtures['novel']=(base[:pos]+replacement+base[pos+1:],'detected')
    settings=dict(annotation_enabled=False,annotation_min_coverage=90,min_final_called_fraction=.8,
        typing_enabled=False,typing_min_identity=95,typing_min_coverage=90,ct_typing_enabled=False,
        ct_typing_min_called_fraction=.8,mixed_detection_enabled=False,mixed_min_depth=10,
        mixed_min_af=.15,mixed_max_af=.85,mixed_min_strand_reads=2,mixed_het_threshold=50,
        plasmid_mlst_enabled=True,pipeline_version='3.6.0 validation')
    expected={}
    for sample,(sequence,detection) in fixtures.items():
        target=sequence*2;rev=reverse(target)
        exact={g:[i for i,s in values.items() if s in target or s in rev] for g,values in alleles.items()}
        profile={g:ids[0] for g,ids in exact.items() if len(ids)==1}
        matching=[st for st,p in profiles.items() if p==profile] if len(profile)==8 else []
        expected[sample]=str(matching[0]) if detection=='detected' and len(matching)==1 else ''
        work=root/'fixtures'/sample;work.mkdir(parents=True,exist_ok=True)
        previous=Path.cwd();os.chdir(work)
        try:
            Path('consensus.fa').write_text('>plasmid\n'+sequence+'\n')
            plasmid=dict(sample=sample,detection=detection,reference_candidate='NC_012631.1',
                reference_length=len(sequence),consensus_non_N_fraction=1-sequence.count('N')/len(sequence),
                breadth_1x=1,mean_depth=20,mapped_reads=1000,mapped_fragments=500,
                identification_status='VALIDATION_FIXTURE',compatible_candidates=';'.join(panel),
                tied_candidates=';'.join(panel),circular_junction_reads=10)
            with Path('report.tsv').open('w') as h:
                w=csv.DictWriter(h,fieldnames=list(plasmid),delimiter='\t');w.writeheader();w.writerow(plasmid)
            chromosome='N'*1000 if sample=='all_N' else 'ACGT'*250
            Path('chromosome.fa').write_text('>chromosome\n'+chromosome+'\n')
            Path('reference.fai').write_text('chromosome\t1000\t0\t80\t81\n')
            for kind in ['raw','trim']:
                Path(kind+'.tsv').write_text('file\tnum_seqs\tsum_len\tQ30(%)\nreads\t2000\t300000\t95\n')
            Path('coverage.tsv').write_text('sample\tcontig\tlength\tmean_depth\tpercent_callable\tpercent_covered\n'+sample+'\tchromosome\t1000\t20\t100\t100\n')
            Path('count').write_text('2000');
            with gzip.open('variants.vcf.gz','wt') as h: h.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
            Path('settings.json').write_text(json.dumps(settings))
            with contextlib.redirect_stdout(io.StringIO()):
                reports.prepare(SimpleNamespace(sample=sample,consensus='chromosome.fa',raw_stats='raw.tsv',
                    trim_stats='trim.tsv',coverage='coverage.tsv',fai='reference.fai',variants='variants.vcf.gz',
                    aligned_count='count',final_count='count',settings='settings.json',
                    plasmid_report='report.tsv',plasmid_consensus='consensus.fa'))
        finally: os.chdir(previous)
    (root/'metadata.json').write_text(json.dumps(dict(samples=list(fixtures),settings=settings)))
    config='''docker.enabled = true
process.executor = 'local'
process.cpus = 1
process.memory = '1 GB'
executor.queueSize = 4
process {
withName: PLASMID_MLST {
    publishDir = [path: { "${params.outdir}/typing" }, mode: 'copy', pattern: '*.plasmid.mlst.*']
}
withName: CONSENSUS_REPORTS {
    publishDir = [path: { "${params.outdir}/reports" }, mode: 'copy']
}
}
'''
    config+= 'docker.runOptions = '+json.dumps('-v '+str(database.parent)+':/plasmid-mlst-db:ro')+'\n'
    (root/'test.config').write_text(config)
    cmd=['nextflow','-c',str(root/'test.config'),'run',str(ROOT/'tests/plasmid_mlst.nf'),
         '--database','/plasmid-mlst-db/'+database.name,'--fixtures',str(root/'fixtures'),
         '--metadata',str(root/'metadata.json'),'--outdir',str(root/'results'),'-ansi-log','false']
    with (root/'nextflow.log').open('w') as log:
        subprocess.run(cmd,cwd=root,stdout=log,stderr=subprocess.STDOUT,check=True)
    with (root/'results/reports/plasmid_mlst_summary.tsv').open() as h:
        actual={r['sample']:r for r in csv.DictReader(h,delimiter='\t')}
    assert set(actual)==set(fixtures)
    for sample,row in actual.items():
        assert row['plasmid_mlst_st']==expected[sample], (sample,row,expected[sample])
    assert actual['rotated']['plasmid_mlst_st']==actual['reverse_rotated']['plasmid_mlst_st']=='2'
    for sample,status in [('masked','PARTIAL_PROFILE'),('novel','NOVEL_ALLELE_CANDIDATE'),
                          ('weak','INSUFFICIENT_PLASMID_EVIDENCE'),('negative','NOT_DETECTED'),('all_N','NO_CALLABLE_SEQUENCE')]:
        assert actual[sample]['plasmid_mlst_status']==status,(sample,actual[sample])
    assert before==sha(database),'Shared database was modified'
    validation=dict(samples=len(actual),panel_records=len(panel),database_sha256=before,
        database_unchanged=True,launcher_invisible_database=True,
        status_counts=dict(collections.Counter(r['plasmid_mlst_status'] for r in actual.values())),
        expected_sts=expected,limitations='Authentic local snapshot; does not validate clinical sensitivity or the S3-mounted production database.')
    (root/'validation.json').write_text(json.dumps(validation,indent=2)+'\n')
    print(json.dumps(validation,indent=2));print('Artifacts: '+str(root))


if __name__=='__main__':main()
