#!/usr/bin/env python3
"""Matched-read comparison of plain SPAdes and assembly-only correction/merging.

This measures contig representation of a supplied comparison genome. It does
not replace final polishing/validation or establish biological repeat copy number.
"""
import argparse
import csv
import json
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[1]


def fasta(path):
    records, name = {}, None
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            name = line[1:].split()[0]
            records[name] = []
        else:
            records[name].append(line.strip().upper())
    return {name: ''.join(parts) for name, parts in records.items()}


def n50(lengths):
    total, accumulated = sum(lengths), 0
    for size in sorted(lengths, reverse=True):
        accumulated += size
        if accumulated >= total / 2:
            return size
    return 0


def compare(label, contigs, reference, annotation, work):
    references, queries = fasta(reference), fasta(contigs)
    paf = work / (label + '.comparison.paf')
    with paf.open('w') as handle:
        subprocess.run(['minimap2','-x','asm5','-c','--cs=long','--secondary=no','-t','2',str(reference),str(contigs)],
                       stdout=handle, check=True)
    covered = {name: bytearray(len(sequence)) for name,sequence in references.items()}
    mismatches, inserted, deleted = 0, 0, 0
    for line in paf.read_text().splitlines():
        fields=line.split('\t')
        if int(fields[10])<500 or int(fields[11])<20 or int(fields[9])/int(fields[10])<0.95:
            continue
        chrom, position=fields[5], int(fields[7])
        cs=next(tag[5:] for tag in fields[12:] if tag.startswith('cs:Z:'))
        tokens=re.findall(r':\d+|=[A-Za-z]+|\*[A-Za-z]{2}|\+[A-Za-z]+|-[A-Za-z]+',cs)
        if ''.join(tokens)!=cs:raise ValueError('Invalid cs tag')
        for token in tokens:
            operation=token[0]
            size=int(token[1:]) if operation==':' else 1 if operation=='*' else len(token)-1
            if operation in ':=*':
                covered[chrom][position:position+size]=b'\x01'*size
                if operation=='*' and 'n' not in token.lower():mismatches+=1
                position+=size
            elif operation=='-':
                deleted+=size
                position+=size
            elif operation=='+':
                inserted+=size
    lengths=[len(sequence) for sequence in queries.values() if len(sequence)>=500]
    metrics=dict(case=label,contigs_total=len(queries),contigs_ge_500=len(lengths),
        contig_bases_ge_500=sum(lengths),contig_n50=n50(lengths),
        comparison_genome_length=sum(map(len,references.values())),
        comparison_bases_represented=sum(sum(bits) for bits in covered.values()),
        comparison_bases_unrepresented=sum(len(bits)-sum(bits) for bits in covered.values()),
        alignment_substitutions=mismatches,alignment_inserted_bases=inserted,alignment_deleted_bases=deleted)
    if annotation:
        features=[]
        for line in Path(annotation).read_text().splitlines():
            if line=='##FASTA':break
            if line.startswith('#') or not line.strip():continue
            fields=line.split('\t')
            if len(fields)<9:raise ValueError('Invalid GFF feature row')
            if fields[2]=='rRNA':
                chrom=fields[0] if fields[0] in covered else next(iter(covered)) if len(covered)==1 else None
                if chrom is None:raise ValueError('Annotation/reference identifiers differ')
                start,end=int(fields[3])-1,int(fields[4])
                features.append(sum(covered[chrom][start:end])/(end-start))
        metrics.update(comparison_rrna_features=len(features),rrna_features_ge_99pct_represented=sum(value>=0.99 for value in features))
    return metrics


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sample',required=True)
    parser.add_argument('--reads',nargs='+',type=Path,required=True)
    parser.add_argument('--reference',type=Path,required=True)
    parser.add_argument('--annotation',type=Path)
    parser.add_argument('--workdir',type=Path,required=True)
    parser.add_argument('--threads',type=int,default=4)
    parser.add_argument('--memory-gb',type=int,default=8)
    parser.add_argument('--genome-size',type=int,default=1040000)
    parser.add_argument('--reuse',action='store_true',help='Reuse completed baseline/corrected_merged assemblies and preprocessing')
    args=parser.parse_args()
    work=args.workdir.resolve();work.mkdir(parents=True,exist_ok=True)
    reference=args.reference.resolve()
    reads=[path.resolve() for path in args.reads]
    preprocess_dir=work/'preprocess';preprocess_dir.mkdir(exist_ok=True)
    metadata=preprocess_dir/(args.sample+'.assembly_preprocess.json')
    if not args.reuse or not metadata.exists():
        subprocess.run(['python3',str(ROOT/'bin/assembly_preprocess.py'),'--sample',args.sample,'--reads',
            *map(str,reads),'--correction','--merging','--threads',str(args.threads),'--genome-size',str(args.genome_size)],
            cwd=preprocess_dir,check=True)
    prepared=json.loads(metadata.read_text())
    raw_args=['-s',str(reads[0])] if len(reads)==1 else ['-1',str(reads[0]),'-2',str(reads[1])]
    if prepared['assembly_layout']=='single':new_args=['-s',str(preprocess_dir/'assembly_1.fastq.gz')]
    elif prepared['assembly_layout']=='merged_only':new_args=['-s',str(preprocess_dir/'assembly_merged.fastq.gz')]
    else:
        new_args=['-1',str(preprocess_dir/'assembly_1.fastq.gz'),'-2',str(preprocess_dir/'assembly_2.fastq.gz')]
        if prepared['assembly_layout']=='paired_merged':new_args+=['--merged',str(preprocess_dir/'assembly_merged.fastq.gz')]
    rows=[]
    for label,inputs in [('baseline',raw_args),('corrected_merged',new_args)]:
        directory=work/label;contigs=directory/'contigs.fasta'
        if not args.reuse or not contigs.exists():
            if directory.exists():raise ValueError('Refusing to overwrite an existing incomplete benchmark directory: '+str(directory))
            with (work/(label+'.spades.log')).open('w') as log:
                subprocess.run(['spades.py','--only-assembler',*inputs,'-t',str(args.threads),'-m',str(args.memory_gb),'-o',str(directory)],
                               stdout=log,stderr=subprocess.STDOUT,check=True)
        rows.append(compare(label,contigs,reference,args.annotation,work))
    result=dict(sample=args.sample,reads=list(map(str,reads)),reference=str(reference),
        spades_version=subprocess.check_output(['spades.py','--version'],text=True).strip(),
        preprocessing=prepared,metrics=rows,
        limitation='Matched native-SPAdes experiment on supplied reads; contig representation is not validation of final consensus or repeat copy number')
    (work/'benchmark.json').write_text(json.dumps(result,indent=2)+'\n')
    with (work/'benchmark.tsv').open('w',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]),delimiter='\t');writer.writeheader();writer.writerows(rows)
    print(json.dumps(rows,indent=2))


if __name__=='__main__':main()
