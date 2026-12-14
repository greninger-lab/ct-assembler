#!/usr/bin/env python3
"""Run matched SPAdes versions and prepare a real-GATK polishing comparison."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from output_paths import published_sample_file
import shutil
import subprocess
import time

from benchmark_assembly_preprocessing import compare

IMAGES = {
    'v315': 'quay.io/biocontainers/shovill:1.4.2--hdfd78af_1',
    'v430': 'community.wave.seqera.io/library/spades:4.3.0--ca99aa8b3ff910f5',
}


def sha(path):
    result=hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda:handle.read(1024*1024),b''):result.update(chunk)
    return result.hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--samples',nargs='+',required=True)
    parser.add_argument('--reads-dir',type=Path,required=True)
    parser.add_argument('--existing-results',type=Path,required=True)
    parser.add_argument('--workdir',type=Path,required=True)
    parser.add_argument('--legacy-chir019c',type=Path)
    parser.add_argument('--cpus',type=int,default=4)
    parser.add_argument('--memory-gb',type=int,default=8)
    args=parser.parse_args()
    root=args.workdir.resolve();root.mkdir(parents=True,exist_ok=True)
    rows,measurements,provenance=[],[],[]
    for sample in args.samples:
        reads=args.reads_dir.resolve()/sample/'trim'
        paths=[reads/f'{sample}_trim_R{mate}.fastq.gz' for mate in [1,2]]
        if not all(path.is_file() for path in paths):raise ValueError('Missing paired reads: '+sample)
        fingerprints=[sha(path) for path in paths]
        reference_dir=args.existing_results.resolve()/'assembly/reference_orientation'/sample
        reference=published_sample_file(reference_dir/'selected.oriented.fasta')
        selection_path=published_sample_file(reference_dir/(sample+'.selection.oriented.json'))
        original_selection=json.loads(selection_path.read_text())
        for label,image in IMAGES.items():
            work=root/sample/('v3.15.5' if label=='v315' else 'v4.3.0')
            assembly=work/'spades';contigs=assembly/'contigs.fasta'
            reused=bool(label=='v315' and sample=='CHIR_019C' and args.legacy_chir019c);seconds=None
            if not contigs.exists() and label=='v315' and sample=='CHIR_019C' and args.legacy_chir019c:
                assembly.mkdir(parents=True,exist_ok=True)
                shutil.copy2(args.legacy_chir019c/'contigs.fasta',contigs)
                shutil.copy2(args.legacy_chir019c/'spades.log',assembly/'spades.log')
                reused=True
            if not contigs.exists():
                if assembly.exists():raise ValueError('Existing incomplete assembly; finish or inspect it first: '+str(assembly))
                work.mkdir(parents=True,exist_ok=True)
                command=['docker','run','--rm','--cpus',str(args.cpus),'--memory',str(args.memory_gb+2)+'g',
                    '-v',str(reads)+':/reads:ro','-v',str(work)+':/output',image,'spades.py','--only-assembler',
                    '-1','/reads/'+paths[0].name,'-2','/reads/'+paths[1].name,'-t',str(args.cpus),'-m',str(args.memory_gb),'-o','/output/spades']
                print('Assembling',sample,label,flush=True)
                start=time.monotonic()
                with (work/'container.log').open('w') as handle:
                    subprocess.run(command,stdout=handle,stderr=subprocess.STDOUT,check=True)
                seconds=time.monotonic()-start
            version=subprocess.check_output(['docker','run','--rm',image,'spades.py','--version'],text=True).strip()
            digest=subprocess.check_output(['docker','image','inspect',image,'--format','{{json .RepoDigests}}'],text=True).strip()
            identifier=label+'_'+sample
            selection=dict(original_selection,sample=identifier)
            selected=work/(identifier+'.selection.json');selected.write_text(json.dumps(selection,indent=2)+'\n')
            rows.append(dict(sample=sample,id=identifier,version=label,fastq_1=str(paths[0]),fastq_2=str(paths[1]),
                contigs=str(contigs),reference=str(reference),selection=str(selected)))
            comparison=args.existing_results.resolve()/'consensus'/(sample+'.consensus.fa')
            annotation=published_sample_file(args.existing_results.resolve()/'annotation'/sample/(sample+'.gff3'))
            measurements.append(dict(sample=sample,**compare(label,contigs,comparison,annotation if annotation.exists() else None,work)))
            provenance.append(dict(sample=sample,case=label,version=version,image=image,repo_digests=json.loads(digest),
                reads=list(map(str,paths)),read_sha256=fingerprints,contigs_sha256=sha(contigs),assembly_reference_sha256=sha(reference),
                cpu_threads=args.cpus,memory_gb=args.memory_gb,only_assembler=True,downsampling=False,
                reused_legacy_assembly=reused,elapsed_seconds=seconds,
                library_type='possible_culture_unconfirmed' if sample=='CHIR_019C' else 'unknown'))
            print('Measured',sample,label,flush=True)
    with (root/'polishing.samples.csv').open('w',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    with (root/'contig_comparison.tsv').open('w',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(measurements[0]),delimiter='\t');writer.writeheader();writer.writerows(measurements)
    (root/'benchmark.json').write_text(json.dumps(dict(cases=provenance,metrics=measurements,
        limitation='Matched CtGAP fastp-trimmed reads, not production Trimmomatic outputs. Library types are unconfirmed. Existing consensuses are comparison sequences, not truth sets. Reused legacy CHIR_019C assembly used the same reads, image and 4 CPU/8 GB settings; its runtime is not compared.'),indent=2)+'\n')
    print('Ready for polishing:',root/'polishing.samples.csv',flush=True)


if __name__=='__main__':main()
