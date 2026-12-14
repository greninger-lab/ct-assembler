#!/usr/bin/env python3
"""Compare minimap2 assembly presets with the production hybrid grafting filters."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
from output_paths import published_sample_file, contig_samples
import re
import subprocess
import sys


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def union_length(intervals):
    total=0; end=-1
    for start, stop in sorted(intervals):
        total+=max(0,stop-max(start,end));end=max(end,stop)
    return total


def rejected(fields, thresholds):
    tags={x.split(':',2)[0]:x.split(':',2)[2] for x in fields[12:]}
    if tags.get('tp')=='S':return 'secondary'
    if int(fields[11])<thresholds['min_mapq']:return 'low_mapq'
    if int(fields[10])<thresholds['min_alignment']:return 'short_alignment'
    if int(fields[9])/max(1,int(fields[10]))<thresholds['min_identity']:return 'low_identity'
    tokens=re.findall(r':\d+|=[A-Za-z]+|\*[A-Za-z]{2}|\+[A-Za-z]+|-[A-Za-z]+',tags['cs'])
    if not tokens or ''.join(tokens)!=tags['cs']:raise ValueError('Invalid cs tag')
    if tokens[0][0] in '+-' or tokens[-1][0] in '+-' or any(len(t)-1>thresholds['max_indel'] for t in tokens if t[0] in '+-'):
        return 'large_or_unanchored_indel'
    return ''


def run_case(record, preset, args, helper):
    sample=record['sample'];out=args.outdir/record['run']/sample/preset
    out.mkdir(parents=True,exist_ok=True)
    paf=out/'contigs.paf';thresholds=record['thresholds']
    command=[str(args.minimap2),'-x',preset,'-c','--cs=long','--secondary=no','-t','2',record['reference'],record['contigs']]
    with paf.open('w') as h,(out/'minimap2.log').open('w') as log:
        subprocess.run(command,stdout=h,stderr=log,check=True)
    with (out/'hybrid.log').open('w') as log:
        subprocess.run([sys.executable,str(args.repo/'bin/hybrid_reference.py'),'hybrid','--sample',sample,
            '--contigs',record['contigs'],'--reference',record['reference'],'--selection',record['selection'],
            '--paf',str(paf),'--denovo-assembler',record['assembler'],
            '--min-mapq',str(thresholds['min_mapq']),'--min-identity',str(thresholds['min_identity']),
            '--min-alignment',str(thresholds['min_alignment']),'--max-indel',str(thresholds['max_indel'])],
            cwd=out,stdout=log,stderr=subprocess.STDOUT,check=True)
    metadata=json.loads((out/(sample+'.hybrid.json')).read_text())
    sequences=helper.read_fasta(record['contigs'])
    intervals=defaultdict(list);accepted=defaultdict(list);reasons=defaultdict(Counter)
    rejected_alignments=Counter();number_accepted=0
    for line in paf.read_text().splitlines():
        fields=line.split('\t');name=fields[0]
        intervals[name].append((int(fields[2]),int(fields[3])))
        reason=rejected(fields,thresholds)
        if reason:reasons[name][reason]+=1;rejected_alignments[reason]+=1
        else:accepted[name].append((int(fields[2]),int(fields[3])));number_accepted+=1
    assert dict(rejected_alignments)==metadata['hybrid_rejected_alignments']
    assert number_accepted==metadata['hybrid_accepted_alignments']
    contig_rows=[]
    for name,seq in sequences.items():
        contig_rows.append(dict(run=record['run'],sample=sample,preset=preset,contig=name,length=len(seq),
            status='accepted' if name in accepted else 'mapped_but_rejected' if name in intervals else 'unmapped',
            mapped_query_bases=union_length(intervals[name]),accepted_query_bases=union_length(accepted[name]),
            rejected_alignment_reasons=';'.join(f'{r}:{n}' for r,n in sorted(reasons[name].items()))))
    row=dict(run=record['run'],sample=sample,preset=preset,assembler=record['assembler'],
        reference=record['assembly_reference'],total_contigs=len(sequences),
        contigs_ge_500=sum(len(s)>=500 for s in sequences.values()),
        contigs_with_alignment=len([r for r in contig_rows if r['mapped_query_bases']]),
        contigs_with_accepted_alignment=len([r for r in contig_rows if r['accepted_query_bases']]),
        accepted_contigs_ge_500=sum(r['length']>=500 and r['status']=='accepted' for r in contig_rows),
        unmapped_contigs=sum(r['status']=='unmapped' for r in contig_rows),
        mapped_but_rejected_contigs=sum(r['status']=='mapped_but_rejected' for r in contig_rows),
        mapped_query_bases=sum(r['mapped_query_bases'] for r in contig_rows),
        accepted_query_bases=sum(r['accepted_query_bases'] for r in contig_rows),
        total_query_bases=sum(map(len,sequences.values())),
        accepted_alignments=number_accepted,
        reference_length=sum(len(s) for s in helper.read_fasta(record['reference']).values()),
        hybrid_contig_bases=metadata['hybrid_contig_bases'],
        hybrid_reference_gap_bases=metadata['hybrid_reference_gap_bases'],
        hybrid_conflict_bases=metadata['hybrid_conflict_bases'],
        hybrid_inserted_bases=metadata['hybrid_inserted_bases'],
        hybrid_deleted_bases=metadata['hybrid_deleted_bases'],
        min_mapq=thresholds['min_mapq'],min_identity=thresholds['min_identity'],min_alignment=thresholds['min_alignment'])
    for reason in ['secondary','low_mapq','short_alignment','low_identity','large_or_unanchored_indel']:
        row['rejected_'+reason]=rejected_alignments[reason]
    row['original_asm5_reproduced']=sorted(metadata['hybrid_sequence_sha256'].values())==sorted(record['original_hybrid_sha256'].values()) if preset=='asm5' else ''
    return dict(metrics=row,contigs=contig_rows,command=command,metadata=metadata)


def write_table(path,rows):
    with path.open('w',newline='') as h:
        writer=csv.DictWriter(h,fieldnames=list(rows[0]),delimiter='\t');writer.writeheader();writer.writerows(rows)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--repo',type=Path,required=True);p.add_argument('--source',type=Path,action='append',required=True)
    p.add_argument('--outdir',type=Path,required=True);p.add_argument('--minimap2',type=Path,required=True)
    p.add_argument('--jobs',type=int,default=3)
    args=p.parse_args();args.repo=args.repo.resolve();args.outdir=args.outdir.resolve();args.outdir.mkdir(parents=True,exist_ok=True)
    spec=importlib.util.spec_from_file_location('hybrid',args.repo/'bin/hybrid_reference.py')
    helper=importlib.util.module_from_spec(spec);spec.loader.exec_module(helper)
    records=[]
    for source in args.source:
        for sample in contig_samples(source):
            metadata=json.loads((published_sample_file(source/f'assembly/hybrid/{sample}/{sample}.hybrid.json')).read_text())
            paths=dict(contigs=published_sample_file(source/f'assembly/denovo/{sample}/{sample}.contigs.fasta'),
                reference=published_sample_file(source/f'assembly/reference_orientation/{sample}/selected.oriented.fasta'),
                selection=published_sample_file(source/f'assembly/reference_orientation/{sample}/{sample}.selection.oriented.json'))
            if not all(path.is_file() for path in paths.values()):raise ValueError('Missing input for '+sample)
            records.append(dict(run=source.name,sample=sample,assembler=metadata.get('denovo_assembler','spades'),
                assembly_reference=metadata['assembly_reference'],thresholds=metadata['hybrid_thresholds'],
                original_hybrid_sha256=metadata['hybrid_sequence_sha256'],
                **{k:str(v.resolve()) for k,v in paths.items()},input_sha256={k:digest(v) for k,v in paths.items()}))
    version=subprocess.check_output([str(args.minimap2),'--version'],text=True).strip()
    (args.outdir/'input_manifest.json').write_text(json.dumps(dict(records=records,minimap2_version=version,
        presets=['asm5','asm10','asm20'],policy='Identical contigs and selected reference; preserve original hybrid filters; native production hybrid builder validates cs and grafts sequence. No read polishing or annotation rerun.'),indent=2)+'\n')
    results=[]
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures={pool.submit(run_case,record,preset,args,helper):(record['sample'],preset) for record in records for preset in ['asm5','asm10','asm20']}
        for future in as_completed(futures):
            results.append(future.result())
            if len(results)%15==0:print(f'Completed {len(results)}/{len(futures)} cases',flush=True)
    results.sort(key=lambda r:(r['metrics']['run'],r['metrics']['sample'],['asm5','asm10','asm20'].index(r['metrics']['preset'])))
    write_table(args.outdir/'preset_comparison.tsv',[r['metrics'] for r in results])
    write_table(args.outdir/'contig_mapping.tsv',[c for r in results for c in r['contigs']])
    (args.outdir/'comparison.json').write_text(json.dumps(dict(cases=results,minimap2_version=version),indent=2)+'\n')
    print('Results: '+str(args.outdir/'preset_comparison.tsv'),flush=True)


if __name__=='__main__':main()
