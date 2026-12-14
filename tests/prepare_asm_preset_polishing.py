import csv
import argparse
import hashlib
import json
from pathlib import Path
from output_paths import published_sample_file
import shutil

parser=argparse.ArgumentParser(description='Prepare matched assembly-preset polishing inputs from an alignment audit')
parser.add_argument('--repo',type=Path,required=True)
parser.add_argument('--source',type=Path,required=True)
parser.add_argument('--alignment-audit',type=Path,required=True)
parser.add_argument('--workdir',type=Path,required=True)
parser.add_argument('--presets',nargs='+',choices=['asm5','asm10','asm20'],default=['asm5','asm10'])
args=parser.parse_args()
repo=args.repo.resolve()
source=args.source.resolve()
audit=args.alignment_audit.resolve()/source.name
root=args.workdir.resolve()
root.mkdir(parents=True,exist_ok=True)
(root/'tests').mkdir(exist_ok=True)
for name in ['modules','workflows','bin','assets']:
    path=root/name
    if not path.exists():path.symlink_to(repo/name,target_is_directory=True)
rows=[];records=[]
for sample in ['ERR008584','ERR008586']:
    reads=[source/f'reads/ct/{sample}.target_{mate}.fastq.gz' for mate in [1,2]]
    hashes={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in reads}
    for preset in args.presets:
        case=sample+'_'+preset
        inputs=dict(contigs=published_sample_file(source/f'assembly/denovo/{sample}/{sample}.contigs.fasta'),
            reference=published_sample_file(source/f'assembly/reference_orientation/{sample}/selected.oriented.fasta'),
            selection=published_sample_file(source/f'assembly/reference_orientation/{sample}/{sample}.selection.oriented.json'),
            paf=audit/sample/preset/'contigs.paf')
        assert all(p.is_file() for p in inputs.values())
        metadata=json.loads((audit/sample/preset/(sample+'.hybrid.json')).read_text())
        rows.append(dict(id=case,sample=sample,preset=preset,assembler='spades',fastq_1=str(reads[0]),fastq_2=str(reads[1]),
            **{k:str(v) for k,v in inputs.items()}))
        records.append(dict(case=case,sample=sample,preset=preset,
            input_sha256={**hashes,**{str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs.values()}},
            expected_hybrid_sequence_sha256=metadata['hybrid_sequence_sha256']))
with (root/'samples.csv').open('w',newline='') as h:
    w=csv.DictWriter(h,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
(root/'input_manifest.json').write_text(json.dumps(dict(cases=records,reads_policy='Both arms use identical exported Ct-extracted FASTQs; original broader host-filtered trimmed reads were not retained.',
    policy='Production GATK polishing, duplicate removal, depth=5, BQ/MQ=20, QUAL=30, variant AF=0.8, gap filling and orientation. No subsampling. PAFs are the validated preset audit outputs.'),indent=2)+'\n')
(root/'benchmark.config').write_text('''params.assembly_method='hybrid'
params.max_cpus=2
params.max_memory='4.GB'
params.max_reads=0
params.gap_filling_enabled=true
process.maxForks=2
executor.queueSize=2
process {
 withName: BCFTOOLS_CONSENSUS { publishDir=[path:{ "${params.outdir}/assembly/pre_orientation" },mode:'copy',pattern:'*.fa'] }
 withName: SUBSAMPLE { publishDir=[path:"${params.outdir}/bam",mode:'copy',pattern:'*.final.bam*'] }
 withName: COVERAGE_MASK { publishDir=[path:"${params.outdir}/coverage",mode:'copy',pattern:'*.{bed,tsv}'] }
 withName: FILTER_VARIANTS { publishDir=[path:"${params.outdir}/variants",mode:'copy',pattern:'*.{vcf.gz,vcf.gz.tbi,bed}'] }
}
''')
print('Prepared '+str(len(rows))+' matched polishing cases in '+str(root))
