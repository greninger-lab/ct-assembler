#!/usr/bin/env python3
"""Audit SNP disagreements and new grafted indels in matched preset polishing."""
import argparse
from collections import Counter
import csv
import importlib.util
import json
from pathlib import Path
from output_paths import published_sample_file
import re
import subprocess

COMP=str.maketrans('ACGT','TGCA')


def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module);return module


def align(minimap2,reference,query,path):
    with path.open('w') as h:
        subprocess.run([str(minimap2),'-x','asm20','-c','--cs=long','--secondary=no','-t','2',str(reference),str(query)],stdout=h,check=True)


def junction_support(bam,chrom,boundary,sequence):
    if boundary<10 or boundary+10>len(sequence):return dict(status='EDGE',reads=0,fragments=0,forward=0,reverse=0)
    region=f'{chrom}:{max(1,boundary-200)}-{min(len(sequence),boundary+200)}'
    sam=subprocess.check_output(['samtools','view','-q','20','-F','0xF04',str(bam),region],text=True)
    expected=sequence[boundary-10:boundary+10]
    names=set();strands=Counter();reads=0
    for line in sam.splitlines():
        f=line.split('\t');rp=int(f[3])-1;qp=0;supports=False
        for size,op in re.findall(r'(\d+)([MIDNSHP=X])',f[5]):
            size=int(size)
            if op in 'M=X':
                if rp<=boundary-10 and boundary+10<=rp+size:
                    begin=qp+boundary-10-rp
                    bases=f[9][begin:begin+20];quals=f[10][begin:begin+20]
                    supports=bases==expected and len(quals)==20 and min(ord(q)-33 for q in quals)>=20
                rp+=size;qp+=size
            elif op in 'IS':qp+=size
            elif op in 'DN':rp+=size
        if supports:
            reads+=1;names.add(f[0]);strands['reverse' if int(f[1])&16 else 'forward']+=1
    return dict(status='ASSESSED',reads=reads,fragments=len(names),forward=strands['forward'],reverse=strands['reverse'])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repo',type=Path,required=True);parser.add_argument('--workdir',type=Path,required=True)
    parser.add_argument('--minimap2',type=Path,required=True)
    parser.add_argument('--comparison',type=Path)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args();root=args.workdir.resolve();repo=args.repo.resolve()
    coord=load('coordinates',repo/'tests/unicycler_read_support.py')
    hybrid=load('hybrid',repo/'bin/hybrid_reference.py')
    gap=load('gap',repo/'bin/gap_fill.py')
    data=json.loads((args.comparison or root/'polished_comparison.json').read_text()); cases=data['cases']; baseline=data.get('baseline_preset','asm5'); candidate_preset=data.get('candidate_preset','asm10'); pair_name=f'{candidate_preset}_vs_{baseline}'; results=[]
    for case in cases:
        sample=case['sample'];out=root/'read_support'/sample/pair_name;out.mkdir(parents=True,exist_ok=True)
        diffs=case['paired_comparison']['differences'];requested={d['reference_position'] for d in diffs}
        pair=root/f'comparison/{sample}/{pair_name}.polished.paf'
        candidate=coord.positions(pair,requested,False)
        arms={};segments={}
        for preset in [baseline,candidate_preset]:
            name=sample+'_'+preset
            reference=published_sample_file(root/f'results/assembly/hybrid/{name}/{name}.hybrid.fasta')
            bam=root/f'results/bam/{name}.final.bam'
            assert bam.is_file()
            sequences=hybrid.read_fasta(reference)
            segments[preset]=list(csv.DictReader((published_sample_file(root/f'results/assembly/hybrid/{name}/{name}.hybrid_segments.tsv')).open(),delimiter='\t'))
            mapped={};counts={}
            if requested:
                paf=out/(preset+'.to_hybrid.paf')
                align(args.minimap2,reference,root/f'results/consensus/{name}.consensus.fa',paf)
                wanted=requested if preset==baseline else {v[1] for v in candidate.values()}
                mapped=coord.positions(paf,wanted)
                bed=out/(preset+'.bed')
                bed.write_text(''.join(f'{chrom}\t{pos-1}\t{pos}\n' for chrom,pos,strand in sorted(set(mapped.values()))))
                pileup=out/(preset+'.pileup')
                with pileup.open('w') as h:
                    if mapped:subprocess.run(['samtools','mpileup','-B','-q','20','-Q','20','--ff','0xF04','-d','100000',
                        '-f',str(reference),'-l',str(bed),str(bam)],stdout=h,check=True)
                for line in pileup.read_text().splitlines():
                    f=line.split('\t');bases,indels=gap.pileup_counts(f[4],f[2].upper())
                    counts[(f[0],int(f[1]))]=dict(counts=dict(bases),depth=int(f[3]),indel_observations=indels)
            arms[preset]=dict(reference=reference,bam=bam,sequences=sequences,mapped=mapped,counts=counts)
        sites=[]
        for d in diffs:
            row=dict(d);p=d['reference_position']
            for preset,base in [(baseline,d['reference_base']),(candidate_preset,d['consensus_base'])]:
                q=p if preset==baseline else candidate.get(p,('',None,''))[1]
                if preset==candidate_preset and candidate.get(p,('',None,''))[2]=='-':base=base.translate(COMP)
                placement=arms[preset]['mapped'].get(q)
                evidence=dict(status='UNMAPPED_POSITION')
                if placement:
                    chrom,pos,strand=placement
                    c=arms[preset]['counts'].get((chrom,pos),dict(counts={},depth=0,indel_observations=0))
                    expected=base if strand=='+' else base.translate(COMP)
                    depth=sum(c['counts'].get(b,0) for b in 'ACGT')
                    evidence=dict(status='ASSESSED',hybrid_contig=chrom,hybrid_position=pos,strand=strand,**c,
                        consensus_base_in_hybrid_orientation=expected,consensus_base_fraction=c['counts'].get(expected,0)/depth if depth else None)
                row[preset]=evidence
            sites.append(row)
        deleted=set();baseline_insertions={}
        for s in segments[baseline]:
            start,end=int(s['reference_start_0based']),int(s['reference_end'])
            if s['source']=='contig_deletion':deleted.update((s['selected_reference'],p) for p in range(start,end))
            if s['source']=='contig_insertion':
                seq=next(iter(arms[baseline]['sequences'].values()))[int(s['hybrid_start_0based']):int(s['hybrid_end'])]
                baseline_insertions[(s['selected_reference'],start)]=seq
        events=[];chrom,sequence=next(iter(arms[candidate_preset]['sequences'].items()))
        for s in segments[candidate_preset]:
            start,end=int(s['reference_start_0based']),int(s['reference_end'])
            hs,he=int(s['hybrid_start_0based']),int(s['hybrid_end'])
            if s['source']=='contig_deletion' and end-start>=50:
                new=sum((s['selected_reference'],p) not in deleted for p in range(start,end))
                if new>=50:events.append(dict(operation='deletion',reference=s['selected_reference'],reference_start_0based=start,reference_end=end,
                    length=end-start,new_deleted_reference_bases=new,hybrid_boundary=hs,
                    junction=junction_support(arms[candidate_preset]['bam'],chrom,hs,sequence)))
            elif s['source']=='contig_insertion' and he-hs>=50 and baseline_insertions.get((s['selected_reference'],start))!=sequence[hs:he]:
                events.append(dict(operation='insertion',reference=s['selected_reference'],reference_offset_0based=start,length=he-hs,
                    hybrid_start_0based=hs,hybrid_end=he,
                    left_junction=junction_support(arms[candidate_preset]['bam'],chrom,hs,sequence),
                    right_junction=junction_support(arms[candidate_preset]['bam'],chrom,he,sequence)))
        results.append(dict(sample=sample,jointly_called_substitutions=len(diffs),sites=sites,new_large_grafted_indels=events))
    (args.output or root/'read_support.json').write_text(json.dumps(dict(cases=results,baseline_preset=baseline,candidate_preset=candidate_preset,
        snp_policy='Existing deduplicated BAMs; MQ/BQ>=20, flags 0xF04 excluded, BAQ disabled; asm20 translates consensus coordinates to each hybrid BAM.',
        indel_policy='New grafted events >=50 bp. Primary deduplicated reads with MQ>=20 must span the candidate hybrid junction with exact, BQ>=20 10-bp flanks on both sides. Positive spanners do not estimate allele fraction or establish repeat copy number.'),indent=2)+'\n')
    print('Saved read support to '+str(args.output or root/'read_support.json'))


if __name__=='__main__':main()
