#!/usr/bin/env python3
"""Compare matched read-polished assembly-preset arms, using asm20 for evaluation."""
import argparse
import csv
import hashlib
import importlib.util
import json
import os
from pathlib import Path
from output_paths import published_sample_file
import re
import sys


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repo',type=Path,required=True);parser.add_argument('--source',type=Path,required=True)
    parser.add_argument('--workdir',type=Path,required=True);parser.add_argument('--minimap2',type=Path,required=True)
    parser.add_argument('--evaluation-helper',type=Path)
    parser.add_argument('--presets',nargs='+',choices=['asm5','asm10','asm20'],default=['asm5','asm10'])
    parser.add_argument('--baseline',choices=['asm5','asm10','asm20'],default='asm5')
    parser.add_argument('--candidate',choices=['asm5','asm10','asm20'],default='asm10')
    parser.add_argument('--output-prefix',default='polished_comparison')
    args=parser.parse_args();root=args.workdir.resolve();repo=args.repo.resolve();source=args.source.resolve()
    if args.baseline==args.candidate or args.baseline not in args.presets or args.candidate not in args.presets:
        parser.error('Baseline and candidate must be distinct members of --presets')
    sys.path.insert(0,str(repo/'tests'));os.environ['PATH']=str(args.minimap2.resolve().parent)+os.pathsep+os.environ['PATH']
    spec=importlib.util.spec_from_file_location('evaluation',args.evaluation_helper or repo/'tests/compare_polished_consensus.py')
    evaluator=importlib.util.module_from_spec(spec);spec.loader.exec_module(evaluator)
    spec=importlib.util.spec_from_file_location('audit',repo/'tests/contig_alignment_presets.py')
    audit=importlib.util.module_from_spec(spec);spec.loader.exec_module(audit)
    expected={case['case']:case for case in json.loads((root/'input_manifest.json').read_text())['cases']}
    samples=sorted({case['sample'] for case in expected.values()});details=[];rows=[]
    for sample in samples:
        out=root/'comparison'/sample;out.mkdir(parents=True,exist_ok=True)
        manual=source/f'consensus/{sample}.consensus.fa'
        annotation=published_sample_file(source/f'annotation/{sample}/{sample}.gff3')
        cases={}
        for preset in args.presets:
            name=sample+'_'+preset
            fasta=root/f'results/consensus/{name}.consensus.fa'
            hybrid=json.loads((published_sample_file(root/f'results/assembly/hybrid/{name}/{name}.hybrid.json')).read_text())
            assert sorted(hybrid['hybrid_sequence_sha256'].values())==sorted(expected[name]['expected_hybrid_sequence_sha256'].values()),'Hybrid differs from the audited preset case'
            gap=json.loads((root/f'results/assembly/gap_filling/{name}.gap_fill.json').read_text())
            evaluated=evaluator.compare(preset,fasta,manual,annotation,out,alignment_preset='asm20')
            rrna=evaluated['rrna']
            row=dict(sample=sample,preset=preset,**evaluated['metrics'],
                masked_percent=100*evaluated['metrics']['ns']/evaluated['metrics']['length'],
                rrna_min_called_fraction=min(f['called_fraction'] for f in rrna),
                rrna_overall_called_fraction=sum((f['end']-f['start']+1)*f['called_fraction'] for f in rrna)/sum(f['end']-f['start']+1 for f in rrna),
                hybrid_reference_gap_bases=hybrid['hybrid_reference_gap_bases'],gap_filled_bases=gap['gap_filled_bases'])
            coverage=list(csv.DictReader((root/f'results/coverage/{name}.coverage.tsv').open(),delimiter='\t'))
            row['strict_callable_percent']=sum(float(r['percent_callable'])*int(r['length']) for r in coverage)/sum(int(r['length']) for r in coverage)
            alignment_log=(root/f'results/qc/alignment/{name}.aligned.bowtie2.log').read_text()
            row['read_alignment_percent']=float(re.search(r'([0-9.]+)% overall alignment rate',alignment_log).group(1))
            rows.append(row);cases[preset]=dict(polished=evaluated,hybrid=hybrid,gapfill=gap,coverage=coverage)
        pair_name=f'{args.candidate}_vs_{args.baseline}'
        paired=evaluator.compare(pair_name,root/f'results/consensus/{sample}_{args.candidate}.consensus.fa',
            root/f'results/consensus/{sample}_{args.baseline}.consensus.fa',None,out,alignment_preset='asm20')
        # Retain indel events in the paired coordinate comparison, with the
        # same alignment filtering as the evaluated substitution counts.
        indels=[]
        for line in (out/(pair_name+'.polished.paf')).read_text().splitlines():
            f=line.split('\t')
            if int(f[10])<500 or int(f[11])<20 or int(f[9])/int(f[10])<0.95:continue
            pos=int(f[7]);cs=next(t[5:] for t in f[12:] if t.startswith('cs:Z:'))
            for token in re.findall(r':\d+|=[A-Za-z]+|\*[A-Za-z]{2}|\+[A-Za-z]+|-[A-Za-z]+',cs):
                size=int(token[1:]) if token[0]==':' else 1 if token[0]=='*' else len(token)-1
                if token[0] in '+-':indels.append(dict(reference=f[5],reference_offset_0based=pos,
                    operation='insertion' if token[0]=='+' else 'deletion',length=size,
                    contains_masked_bases='N' in token.upper(),sequence_sha256=hashlib.sha256(token[1:].upper().encode()).hexdigest()))
                if token[0]!='+':pos+=size
        paired['alignment_indels']=indels
        details.append(dict(sample=sample,cases=cases,paired_comparison=paired))
    audit.write_table(root/(args.output_prefix+'.tsv'),rows)
    (root/(args.output_prefix+'.json')).write_text(json.dumps(dict(cases=details,
        presets=args.presets,baseline_preset=args.baseline,candidate_preset=args.candidate,
        evaluation_alignment_preset='asm20',limitations=[
            'Two samples; original consensus and annotation are comparison sequences, not independent truth.',
            'Both polishing arms use identical exported Ct-extracted reads; original broader host-filtered trimmed inputs were not retained.',
            'No read subsampling. Mapping, deduplication, GATK and masking settings match across arms.',
            'Main contig alignment differs among selected presets; gap-tile and orientation presets remain production defaults.',
            'Called length can differ through structural indels and does not alone measure completeness.']),indent=2)+'\n')
    print(json.dumps(rows,indent=2))


if __name__=='__main__':main()
