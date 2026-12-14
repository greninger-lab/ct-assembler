#!/usr/bin/env python3
"""Compare nf-core Unicycler with an existing SPAdes run on identical exported reads.

Both arms are rebuilt/polished with the exported Ct reads. The manual final
genome is a comparison sequence, not independent truth. No source outputs are modified.
"""
import argparse
import csv
import hashlib
import importlib.util
import json
import os
from pathlib import Path
from output_paths import published_sample_file, contig_samples
import re
import shutil
import subprocess

ROOT=Path(__file__).resolve().parents[1]


def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path);module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module);return module


contig_compare=load('contig_compare',ROOT/'tests/benchmark_assembly_preprocessing.py')
polished_compare=load('polished_compare',ROOT/'tests/compare_polished_consensus.py')


def sha(path):
    digest=hashlib.sha256()
    with Path(path).open('rb') as h:
        for data in iter(lambda:h.read(1024*1024),b''):digest.update(data)
    return digest.hexdigest()


def write_if_changed(path, content):
    """Keep Nextflow's input timestamps stable when resuming a comparison."""
    if not path.exists() or path.read_text() != content:
        path.write_text(content)


def alignment_indels(path):
    events=[]
    for line in path.read_text().splitlines():
        f=line.split('\t')
        if int(f[10])<500 or int(f[11])<20 or int(f[9])/int(f[10])<0.95:
            continue
        position=int(f[7])
        cs=next(tag[5:] for tag in f[12:] if tag.startswith('cs:Z:'))
        for token in re.findall(r':\d+|=[A-Za-z]+|\*[A-Za-z]{2}|\+[A-Za-z]+|-[A-Za-z]+',cs):
            size=int(token[1:]) if token[0]==':' else 1 if token[0]=='*' else len(token)-1
            if token[0] in '+-':
                sequence=token[1:].upper()
                events.append(dict(reference=f[5],reference_offset_0based=position,
                    operation='insertion' if token[0]=='+' else 'deletion',length=size,
                    sequence=sequence if size<=200 else '',contains_masked_bases='N' in sequence))
            if token[0]!='+':position+=size
    return events


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,required=True);parser.add_argument('--workdir',type=Path,required=True)
    parser.add_argument('--reuse-assemblies',action='store_true');parser.add_argument('--reuse-polishing',action='store_true')
    parser.add_argument('--minimap2',type=Path,default=shutil.which('minimap2'))
    args=parser.parse_args();source=args.source.resolve();root=args.workdir.resolve();root.mkdir(parents=True,exist_ok=True)
    if not args.minimap2 or not args.minimap2.is_file():parser.error('Install minimap2 or provide --minimap2 /path/to/minimap2')
    os.environ['PATH']=str(args.minimap2.resolve().parent)+os.pathsep+os.environ.get('PATH','')
    samples=contig_samples(source)
    records=[]
    for sample in samples:
        reads=[source/f'reads/ct/{sample}.target_{mate}.fastq.gz' for mate in [1,2]]
        if not all(p.is_file() for p in reads):raise ValueError('Missing exported assembly reads: '+sample)
        records.append(dict(sample=sample,reads=[str(p) for p in reads],read_sha256=[sha(p) for p in reads],
            baseline_contigs_sha256=sha(published_sample_file(source/f'assembly/denovo/{sample}/{sample}.contigs.fasta')),
            selected_reference_sha256=sha(published_sample_file(source/f'assembly/reference_orientation/{sample}/selected.oriented.fasta')),
            comparison_genome_sha256=sha(source/f'consensus/{sample}.consensus.fa')))
    (root/'input_manifest.json').write_text(json.dumps(dict(source=str(source),samples=records,
        reads_policy='Same exported Ct-extracted reads for both assemblies and both polishing arms; differs from the manual run, whose polishing used broader host-filtered trimmed reads.'),indent=2)+'\n')
    with (root/'samples.csv').open('w',newline='') as h:
        w=csv.writer(h);w.writerow(['sample','fastq_1','fastq_2']);w.writerows([r['sample'],*r['reads']] for r in records)
    (root/'benchmark.config').write_text("params.max_cpus=4\nparams.max_memory='8.GB'\nprocess.maxForks=1\nexecutor.queueSize=1\n")
    if not args.reuse_assemblies:
        command=['nextflow','-c',str(ROOT/'nextflow.config'),'-c',str(root/'benchmark.config'),'run',str(ROOT/'tests/unicycler_benchmark.nf'),
            '--benchmark_input',str(root/'samples.csv'),'--outdir',str(root/'results'),'-profile','docker','-ansi-log','false','-resume']
        with (root/'nextflow.log').open('w') as log:subprocess.run(command,cwd=root,stdout=log,stderr=subprocess.STDOUT,check=True)
    polishing=[]
    for sample in samples:
        for assembler in ['spades','unicycler']:
            case=sample+'_'+assembler;directory=root/'polishing_inputs'/case;directory.mkdir(parents=True,exist_ok=True)
            selection=json.loads((published_sample_file(source/f'assembly/reference_orientation/{sample}/{sample}.selection.oriented.json')).read_text())
            selection.update(sample=case,source_sample=sample)
            write_if_changed(directory/'selection.json',json.dumps(selection,indent=2)+'\n')
            contigs=published_sample_file((source if assembler=='spades' else root/'results')/f'assembly/denovo/{sample}/{sample}.contigs.fasta')
            if not contigs.exists():raise ValueError('Assembly did not produce valid contigs: '+str(contigs))
            if assembler=='unicycler':
                # Stable staging avoids invalidating polishing when a completed
                # Nextflow finalizer republishes identical normalized contigs.
                staged=directory/'candidate.contigs.fasta'
                write_if_changed(staged,contigs.read_text())
                contigs=staged
            polishing.append([case,assembler,*[str(source/f'reads/ct/{sample}.target_{m}.fastq.gz') for m in [1,2]],
                str(contigs),str(published_sample_file(source/f'assembly/reference_orientation/{sample}/selected.oriented.fasta')),str(directory/'selection.json')])
    with (root/'polishing.csv').open('w',newline='') as h:
        w=csv.writer(h);w.writerow(['id','assembler','fastq_1','fastq_2','contigs','reference','selection']);w.writerows(polishing)
    (root/'polishing.config').write_text('''params.assembly_method='hybrid'
params.max_cpus=2
params.max_memory='4.GB'
params.max_reads=0
params.gap_filling_enabled=true
process.maxForks=1
executor.queueSize=1
process {
 withName: BCFTOOLS_CONSENSUS { publishDir=[path:{ "${params.outdir}/assembly/pre_orientation" },mode:'copy',pattern:'*.fa'] }
}
''')
    if not args.reuse_polishing:
        run=root/'polishing_run';run.mkdir(exist_ok=True)
        command=['nextflow','-c',str(ROOT/'nextflow.config'),'-c',str(root/'polishing.config'),'run',str(ROOT/'tests/unicycler_polishing_compare.nf'),
            '--benchmark_input',str(root/'polishing.csv'),'--orientation_reference',str(ROOT/'assets/reference/NC_000117.1.fasta'),
            '--outdir',str(root/'polished'),'-profile','docker','-ansi-log','false','-resume']
        with (root/'polishing.log').open('w') as log:subprocess.run(command,cwd=run,stdout=log,stderr=subprocess.STDOUT,check=True)
    details=[];summary=[]
    for sample in samples:
        directory=root/'comparison'/sample;directory.mkdir(parents=True,exist_ok=True)
        reference=source/f'consensus/{sample}.consensus.fa';annotation=published_sample_file(source/f'annotation/{sample}/{sample}.gff3')
        annotation=annotation if annotation.exists() else None
        cases={}
        for assembler in ['spades','unicycler']:
            case=sample+'_'+assembler;fasta=root/f'polished/consensus/{case}.consensus.fa'
            contigs=published_sample_file((source if assembler=='spades' else root/'results')/f'assembly/denovo/{sample}/{sample}.contigs.fasta')
            cm=contig_compare.compare(assembler,contigs,reference,annotation,directory)
            pm=polished_compare.compare(assembler,fasta,reference,annotation,directory)
            hybrid=json.loads((published_sample_file(root/f'polished/assembly/hybrid/{case}/{case}.hybrid.json')).read_text())
            gapfill=json.loads((root/f'polished/assembly/gap_filling/{case}.gap_fill.json').read_text())
            row=dict(sample=sample,assembler=assembler,**pm['metrics'])
            rrna=pm['rrna']
            row.update(rrna_min_called_fraction=min((f['called_fraction'] for f in rrna),default=''),
                rrna_overall_called_fraction=sum((f['end']-f['start']+1)*f['called_fraction'] for f in rrna)
                    /sum(f['end']-f['start']+1 for f in rrna) if rrna else '')
            row.update(denovo_contigs=cm['contigs_total'],denovo_n50_ge_500=cm['contig_n50'],
                denovo_comparison_bases_represented=cm['comparison_bases_represented'],
                denovo_rrna_features_ge_99pct_represented=cm.get('rrna_features_ge_99pct_represented',''),
                hybrid_contig_bases=hybrid['hybrid_contig_bases'],hybrid_reference_gap_bases=hybrid['hybrid_reference_gap_bases'],
                hybrid_conflict_bases=hybrid['hybrid_conflict_bases'])
            row.update(gap_filled_bases=gapfill['gap_filled_bases'],gap_filled_repeat_bases=gapfill['gap_filled_repeat_bases'])
            cases[assembler]=dict(contigs=cm,polished=pm,hybrid=hybrid,gapfill=gapfill)
            summary.append(row)
        paired=polished_compare.compare('unicycler_vs_repolished_spades',
            root/f'polished/consensus/{sample}_unicycler.consensus.fa',root/f'polished/consensus/{sample}_spades.consensus.fa',None,directory)
        paired['alignment_indels']=alignment_indels(directory/'unicycler_vs_repolished_spades.polished.paf')
        details.append(dict(sample=sample,cases=cases,paired_comparison=paired))
    (root/'comparison.json').write_text(json.dumps(dict(cases=details,limitations=[
        'Three samples with unresolved capture/culture metadata; not an independent truth cohort.',
        'Unicycler 0.5.1 bundles SPAdes 4.0.0; baseline is SPAdes 4.3.0, so differences are not attributable to graph processing alone.',
        'Both polishing arms use exported Ct-extracted reads; these differ from the original manual run polishing inputs.',
        'Manual consensus and its Bakta rRNA annotation are comparison references, not independent truth or proof of repeat copy number.']),indent=2)+'\n')
    with (root/'comparison.tsv').open('w',newline='') as h:
        fields=list(dict.fromkeys(key for row in summary for key in row))
        w=csv.DictWriter(h,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(summary)
    print('Comparison: '+str(root/'comparison.tsv'))


if __name__=='__main__':main()
