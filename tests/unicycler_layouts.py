#!/usr/bin/env python3
"""Real nf-core Unicycler validation for supported short-read library layouts."""
import csv
import gzip
from pathlib import Path
from output_paths import published_sample_file
import random
import subprocess
import tempfile

ROOT=Path(__file__).resolve().parents[1]


def main():
    root=Path(tempfile.mkdtemp(prefix='ct-unicycler-layouts-'));rng=random.Random(431)
    sequence=''.join(rng.choices('ACGT',k=20000));rows=[]
    for layout,single in [('raw_paired',False),('raw_single',True),('paired_merged',False),('merged_only',False)]:
        work=root/layout;work.mkdir()
        files=[work/'assembly_1.fastq.gz',work/'assembly_2.fastq.gz',work/'assembly_merged.fastq.gz']
        handles=[gzip.open(path,'wt') for path in files]
        try:
            for n in range(1600):
                start=rng.randrange(len(sequence));fragment=(sequence*2)[start:start+300]
                parts=[fragment[:150],fragment[-150:].translate(str.maketrans('ACGT','TGCA'))[::-1],fragment]
                for mate,(h,read) in enumerate(zip(handles,parts),1):h.write(f'@read{n}/{mate}\n{read}\n+\n'+('I'*len(read))+'\n')
        finally:
            for h in handles:h.close()
        # Deliberately shuffle preprocessed inputs to test pairing/merged-read ordering.
        selected=[files[2],files[1],files[0]] if layout=='paired_merged' else [files[2]] if layout=='merged_only' else files[:1] if single else files[:2]
        rows.append([layout,str(single).lower(),layout,*map(str,selected),*['']*(3-len(selected))])
    with (root/'samples.csv').open('w') as h:
        w=csv.writer(h);w.writerow(['sample','single_end','layout','fastq_1','fastq_2','fastq_3']);w.writerows(rows)
    (root/'test.config').write_text('''params.max_cpus=2
params.max_memory='2.GB'
process.maxForks=1
executor.queueSize=1
process {
 withName: UNICYCLER { ext.args="--kmers 21,55 --depth_filter 0 --spades_options '-m 2' --keep 0" }
}
''')
    command=['nextflow','-c',str(ROOT/'nextflow.config'),'-c',str(root/'test.config'),'run',str(ROOT/'tests/unicycler_layouts.nf'),
        '--input',str(root/'samples.csv'),'--outdir',str(root/'results'),'-profile','docker','-ansi-log','false']
    with (root/'nextflow.log').open('w') as log:subprocess.run(command,cwd=root,stdout=log,stderr=subprocess.STDOUT,check=True)
    for layout,single in [('raw_paired',False),('raw_single',True),('paired_merged',False),('merged_only',False)]:
        fasta=published_sample_file(root/f'results/assembly/denovo/{layout}/{layout}.contigs.fasta')
        assert fasta.exists() and len(fasta.read_text())>15000,(layout,fasta)
        log=(published_sample_file(root/f'results/assembly/denovo/{layout}/{layout}.unicycler.log')).read_text()
        if layout in ['raw_single','merged_only']:assert '-s ' in log
        if layout=='paired_merged':assert '-1 ' in log and '-2 ' in log and '-s ' in log
    print('PASS: raw paired, raw single, paired+merged (shuffled inputs), and fully merged libraries')
    print('Artifacts: '+str(root))


if __name__=='__main__':main()
