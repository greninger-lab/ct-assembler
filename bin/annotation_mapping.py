#!/usr/bin/env python3
"""Remap retained chromosome/plasmid read ends to final Bakta coordinates."""
import argparse
import json
from pathlib import Path
import re
import subprocess
import tempfile


def fasta_lengths(path):
    result={};name=None
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            name=line[1:].split()[0]
            if not name or name in result:raise ValueError('Missing or duplicate annotation FASTA identifier')
            result[name]=0
        elif line.strip():
            if name is None:raise ValueError('FASTA sequence before header')
            result[name]+=len(line.strip())
    if not result or any(length==0 for length in result.values()):raise ValueError('Empty annotation sequence')
    return result


def command(args,log,output=None):
    log.write(' '.join(map(str,args))+'\n');log.flush()
    return subprocess.run(list(map(str,args)),stdout=output if output is not None else subprocess.PIPE,
                          stderr=log,text=True,check=True).stdout


def fastq_count(path):
    count=0
    with Path(path).open() as handle:
        while True:
            name=handle.readline()
            if not name:break
            seq,separator,quality=handle.readline(),handle.readline(),handle.readline()
            if not name.startswith('@') or not separator.startswith('+') or not quality or len(seq.rstrip())!=len(quality.rstrip()):
                raise ValueError('Malformed extracted FASTQ: '+str(path))
            count+=1
    return count


def map_reads(sample,chromosome_bam,plasmid_bams,reference,outdir,cpus=1):
    if cpus<1:raise ValueError('cpus must be positive')
    folder=Path(outdir).resolve();folder.mkdir(parents=True,exist_ok=True)
    reference=Path(reference).resolve();lengths=fasta_lengths(reference)
    has_plasmid=any(name.startswith(sample+'_') and re.fullmatch(r'plasmid(?:_\d+)?',name[len(sample)+1:]) for name in lengths)
    if has_plasmid and not plasmid_bams:raise ValueError('Plasmid annotation requires its dedicated retained BAMs')
    sources=[('chromosome',Path(chromosome_bam).resolve())]
    if has_plasmid:sources.extend(('plasmid_linear' if index==0 else 'plasmid_rotated' if index==1 else 'plasmid',
                                  Path(path).resolve()) for index,path in enumerate(plasmid_bams))
    output=folder/(sample+'.annotation.aligned.bam')
    with (folder/(sample+'.annotation.commands.log')).open('w') as log, tempfile.TemporaryDirectory(prefix='annotation-reads-',dir=folder) as temporary:
        temp=Path(temporary);sorted_sources=[];provenance=[]
        for index,(role,bam) in enumerate(sources):
            command(['samtools','quickcheck',bam],log)
            header=command(['samtools','view','-H',bam],log)
            for line in header.splitlines():
                if line.startswith('@RG\t'):
                    tags=dict(field.split(':',1) for field in line.split('\t')[1:])
                    if tags.get('SM') and tags['SM']!=sample:raise ValueError('Retained BAM sample does not match annotation sample')
            count=int(command(['samtools','view','-c','-F','0xF04',bam],log).strip())
            provenance.append(dict(role=role,bam=str(bam),retained_primary_reads=count))
            sorted_bam=temp/f'source_{index}.qname.bam'
            command(['samtools','sort','-n','-m','128M','-@',cpus,'-o',sorted_bam,bam],log)
            sorted_sources.append(sorted_bam)
        merged=sorted_sources[0]
        if len(sorted_sources)>1:
            merged=temp/'retained.qname.bam'
            command(['samtools','merge','-n','-@',cpus,'-o',merged,*sorted_sources],log)
        fastqs={key:temp/(key+'.fastq') for key in ['read1','read2','singleton','unpaired']}
        # Name-grouped fastq emits each read category once, even if both plasmid
        # linearizations retain it. -s preserves missing-mate read ends.
        command(['samtools','fastq','-n','-F','0xF04','-1',fastqs['read1'],'-2',fastqs['read2'],
                 '-s',fastqs['singleton'],'-0',fastqs['unpaired'],merged],log)
        counts={key:fastq_count(path) for key,path in fastqs.items()}
        if counts['read1']!=counts['read2']:raise ValueError('Extracted paired FASTQs are not synchronized')
        total=sum(counts.values())
        read_args=[]
        if counts['read1']:read_args+=['-1',str(fastqs['read1']),'-2',str(fastqs['read2'])]
        singles=[str(fastqs[key]) for key in ['singleton','unpaired'] if counts[key]]
        if singles:read_args+=['-U',','.join(singles)]
        sam=temp/'annotation.sam'
        if total:
            index=temp/'annotation_index'
            command(['bowtie2-build','--threads',cpus,reference,index],log)
            with sam.open('w') as handle,(folder/(sample+'.annotation.bowtie2.log')).open('w') as align_log:
                args=['bowtie2','--very-sensitive','--no-unal','--threads',str(cpus),'-x',str(index),*read_args,
                      '--rg-id',sample,'--rg','SM:'+sample,'--rg','LB:'+sample,'--rg','PL:ILLUMINA']
                subprocess.run(args,stdout=handle,stderr=align_log,check=True)
        else:
            sam.write_text('@HD\tVN:1.6\tSO:unsorted\n'+''.join(f'@SQ\tSN:{name}\tLN:{length}\n' for name,length in lengths.items())+
                           f'@RG\tID:{sample}\tSM:{sample}\tPL:ILLUMINA\n')
            (folder/(sample+'.annotation.bowtie2.log')).write_text('No retained read ends available for annotation mapping.\n')
        command(['samtools','sort','-m','128M','-@',cpus,'-o',output,sam],log)
        command(['samtools','quickcheck',output],log)
        mapped=int(command(['samtools','view','-c','-F','0xF04',output],log).strip())
        if mapped>total:raise ValueError('Annotation mapping produced more primary alignments than input read ends')
    result=dict(sample=sample,reference=str(reference),reference_lengths=lengths,sources=provenance,
        extraction='Primary retained read ends; one FASTQ entry per query name/read category; reverse orientation restored; missing mates retained as single-end reads',
        chromosome_source='Final duplicate-filtered/subsampled assembly BAM; no reads added from the full trimmed FASTQs',
        plasmid_source='Dedicated retained linear/rotated plasmid BAMs; not chromosome-subsampled',
        paired_read_ends=counts['read1']+counts['read2'],singleton_read_ends=counts['singleton'],unpaired_read_ends=counts['unpaired'],
        extracted_read_ends=total,mapped_primary_alignments=mapped,
        duplicate_source_records_removed=sum(source['retained_primary_reads'] for source in provenance)-total)
    (folder/(sample+'.annotation_mapping.json')).write_text(json.dumps(result,indent=2)+'\n')
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sample',required=True)
    parser.add_argument('--chromosome-bam',required=True)
    parser.add_argument('--plasmid-bams',nargs='*',default=[])
    parser.add_argument('--reference',required=True)
    parser.add_argument('--outdir',default='.')
    parser.add_argument('--cpus',type=int,default=1)
    args=parser.parse_args()
    map_reads(args.sample,args.chromosome_bam,args.plasmid_bams,args.reference,args.outdir,args.cpus)


if __name__=='__main__':main()
