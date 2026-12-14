#!/usr/bin/env python3
"""Real Kraken2/KrakenTools filtering with small synthetic databases; no network taxonomy download."""
import argparse
import csv
import gzip
import json
from pathlib import Path
import random
import subprocess
import tempfile

ROOT=Path(__file__).resolve().parents[1]
IMAGE='quay.io/biocontainers/mulled-v2-8706a1dd73c6cc426e12dd4dd33a5e917b3989ae:c8cbdc8ff4101e6745f8ede6eb5261ef98bdaff4-0'


def fasta(path):
    records={}
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):name=line[1:].split()[0];records[name]=''
        elif line.strip():records[name]+=line.strip()
    return records


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--workdir',type=Path)
    parser.add_argument('--full',action='store_true',help='Also run the full hybrid assembly workflow on synthetic reads')
    parser.add_argument('--trim',action='store_true',help='Exercise default Trimmomatic trimming in the full workflow')
    args=parser.parse_args();root=(args.workdir or Path(tempfile.mkdtemp(prefix='ct-kraken-test-'))).resolve()
    root.mkdir(parents=True,exist_ok=True);rng=random.Random(813)
    seqs={name:''.join(rng.choices('ACGT',k=12000)) for name in ['human','ct','strain','other','unknown']}
    seqs['plasmid']=fasta(ROOT/'assets/reference/ct_plasmids_ncbi_unique.fasta')['NC_007430.1']
    taxa=[(1,1,'no rank','root'),(2,1,'superkingdom','Bacteria'),(810,2,'genus','Chlamydia'),
          (813,810,'species','Chlamydia trachomatis'),(100813,813,'no rank','Synthetic Ct strain'),
          (562,2,'species','Escherichia coli'),(9606,1,'species','Homo sapiens')]
    for db_name,entries in [('host',[('human',9606)]),('standard',[('human',9606),('ct',813),('strain',100813),('other',562)])]:
        db=root/db_name;tax=db/'taxonomy';tax.mkdir(parents=True,exist_ok=True)
        (tax/'nodes.dmp').write_text(''.join(f'{i}\t|\t{parent}\t|\t{rank}\t|\n' for i,parent,rank,name in taxa))
        (tax/'names.dmp').write_text(''.join(f'{i}\t|\t{name}\t|\t\t|\tscientific name\t|\n' for i,parent,rank,name in taxa))
        source=root/(db_name+'.fa');source.write_text(''.join(f'>kraken:taxid|{taxid}|{name}\n{seqs[name]}\n' for name,taxid in entries))
        if not (db/'hash.k2d').exists():
            subprocess.run(['docker','run','--rm','-v',str(root)+':/data',IMAGE,'bash','-c',
                f'kraken2-build --add-to-library /data/{source.name} --db /data/{db_name} --no-masking && '
                f'kraken2-build --build --db /data/{db_name} --threads 2'],check=True)
    rows=[]
    cases={'paired':[('ct','ct'),('strain','strain'),('plasmid','plasmid'),('other','other'),
                     ('unknown','unknown'),('human','human'),('human','ct')],
           'single':[('ct',),('strain',),('plasmid',),('other',),('unknown',),('human',)],
           'host_only':[('human','human')], 'no_target':[('other','other')]}
    for sample,fragments in cases.items():
        paired=len(fragments[0])==2;paths=[root/f'{sample}_{mate}.fastq.gz' for mate in range(1,3 if paired else 2)]
        handles=[gzip.open(path,'wt') for path in paths]
        try:
            for n,parts in enumerate(fragments):
                for mate,name in enumerate(parts):
                    seq=seqs[name][1000+mate*200:1150+mate*200]
                    handles[mate].write(f'@{name}_{n}/{mate+1}\n{seq}\n+\n'+('I'*len(seq))+'\n')
        finally:
            for h in handles:h.close()
        rows.append([sample,str(paths[0]),str(paths[1]) if paired else ''])
    # A mixed template has different source labels but the same paired identifier.
    p=root/'paired_2.fastq.gz'
    with gzip.open(p,'rt') as h:text=h.read()
    with gzip.open(p,'wt') as h:h.write(text.replace('@ct_6/2','@human_6/2'))
    with (root/'samples.csv').open('w') as h:
        w=csv.writer(h);w.writerow(['sample','fastq_1','fastq_2']);w.writerows(rows)
    config='''docker.enabled=true
process.cpus=2
process.memory='2 GB'
executor.queueSize=4
params.skip_host_removal=false
params.skip_taxon_extraction=false
params.kraken_taxid=813
params.kraken_include_parents=false
params.kraken_host_db_mount='/test-db/host'
params.kraken_standard_db_mount='/test-db/standard'
process {
 withName: KRAKEN2_REMOVE_HUMAN { ext.prefix={ "${meta.id}.host" }; publishDir=[path:{ "${params.outdir}/host" },mode:'copy'] }
 withName: KRAKEN2_KRAKEN2 { ext.prefix={ "${meta.id}.taxonomy" }; publishDir=[path:{ "${params.outdir}/taxonomy" },mode:'copy'] }
 withName: KRAKEN2_EXTRACT { publishDir=[path:{ "${params.outdir}/target" },mode:'copy'] }
 withName: READ_FILTER_COUNTS { publishDir=[path:{ "${params.outdir}/metrics" },mode:'copy',pattern:'*.json'] }
}
'''
    config+='docker.runOptions='+json.dumps('-v '+str(root)+':/test-db:ro')+'\n'
    (root/'test.config').write_text(config)
    command=['nextflow','-c',str(root/'test.config'),'run',str(ROOT/'tests/kraken_filtering.nf'),
             '--input',str(root/'samples.csv'),'--outdir',str(root/'results'),'-ansi-log','false','-resume']
    with (root/'nextflow.log').open('w') as log:subprocess.run(command,cwd=root,stdout=log,stderr=subprocess.STDOUT,check=True)
    expected={'paired':(14,10,4),'single':(6,5,2),'host_only':(2,0,0),'no_target':(2,2,0)}
    for sample,counts in expected.items():
        result=json.loads((root/f'results/metrics/{sample}.read_filter.json').read_text())
        actual=tuple(result['counts'][key] for key in ['raw','host','target'])
        assert actual==counts,(sample,actual,counts)
    # Unclassified plasmid reads remain in the host-retained stream but are absent from Ct extraction.
    with gzip.open(root/'results/host/paired.host.unclassified_1.fastq.gz','rt') as h:
        assert '@plasmid_2/1' in h.read()
    with gzip.open(root/'results/target/paired.target_1.fastq.gz','rt') as h:
        text=h.read();assert '@plasmid' not in text and '@ct_0' in text and '@strain_1' in text
    (root/'validation.json').write_text(json.dumps(dict(expected_counts=expected,passed=True,
        limitations='Synthetic taxonomy/classification, not clinical host-depletion sensitivity or production DB validation.'),indent=2)+'\n')
    print('PASS: human removal, synchronized mates, Ct+descendants extraction, unclassified plasmid retention and empty outputs')
    print('Artifacts: '+str(root))
    if args.full:
        (root/'chromosome.fasta').write_text('>chromosome\n'+seqs['ct']+'\n')
        (root/'plasmid.fasta').write_text('>NC_007430.1\n'+seqs['plasmid']+'\n')
        full_rows=[]
        for sample,sources in [('positive',[('ct',3000),('plasmid',1000),('human',500),('other',500)]),
                               ('host_only',[('human',50)]),('no_target',[('other',100)])]:
            paths=[root/f'full_{sample}_{mate}.fastq.gz' for mate in [1,2]]
            handles=[gzip.open(path,'wt') for path in paths]
            n=0
            try:
                for source,number in sources:
                    sequence=seqs[source]
                    for _ in range(number):
                        start=rng.randrange(len(sequence));fragment=(sequence*2)[start:start+350]
                        parts=[fragment[:150],fragment[-150:].translate(str.maketrans('ACGT','TGCA'))[::-1]]
                        for mate,read in enumerate(parts):
                            handles[mate].write(f'@{sample}_{n}/{mate+1}\n{read}\n+\n'+('I'*len(read))+'\n')
                        n+=1
            finally:
                for h in handles:h.close()
            full_rows.append([sample,str(paths[0]),str(paths[1])])
        with (root/'full_samples.csv').open('w') as h:
            w=csv.writer(h);w.writerow(['sample','fastq_1','fastq_2']);w.writerows(full_rows)
        # Use the production configuration and only override mounted DB locations.
        (root/'full.config').write_text('docker.runOptions='+json.dumps('-v '+str(root)+':/test-db:ro')+'\n'
            +'params.kraken_host_db_mount="/test-db/host"\nparams.kraken_standard_db_mount="/test-db/standard"\n')
        command=['nextflow','run',str(ROOT),'-c',str(root/'full.config'),'-profile','docker',
            '--input',str(root/'full_samples.csv'),'--fasta',str(root/'chromosome.fasta'),
            '--chromosome_panel',str(root/'chromosome.fasta'),'--plasmid_panel',str(root/'plasmid.fasta'),
            '--outdir',str(root/('full_trim_results' if args.trim else 'full_results')),'--skip_dedup','--max_reads','0',
            '--orient_consensus','false','--max_cpus','2','--max_memory','4.GB',
            '--annotation_enabled','false','--ompa_typing_enabled','false','--mlst_enabled','false','--ct_typing_enabled','false',
            '--plasmid_mlst_enabled','false','--mixed_detection_enabled','false','-ansi-log','false','-resume']
        if not args.trim: command.append('--skip_trimming')
        full_output=root/('full_trim_results' if args.trim else 'full_results')
        with (root/('full_trim_nextflow.log' if args.trim else 'full_nextflow.log')).open('w') as log:
            subprocess.run(command,cwd=root,stdout=log,stderr=subprocess.STDOUT,check=True)
        with (full_output/'reports/ct_assembler_all_samples_summary.tsv').open() as h:
            summaries={r['sample']:r for r in csv.DictReader(h,delimiter='\t')}
        assert set(summaries)=={'positive','host_only','no_target'}
        positive=summaries['positive']
        assert positive['assembly_input_reads']=='6000',positive
        assert positive['host_removed_reads']=='1000',positive
        assert positive['plasmid_status']=='detected',positive
        assert positive['denovo_status']=='ASSEMBLED',positive
        for sample in ['host_only','no_target']:
            assert summaries[sample]['denovo_status']=='NO_TARGET_READS',summaries[sample]
            assert summaries[sample]['taxon_extraction_status']=='NO_TARGET_READS',summaries[sample]
            assert summaries[sample]['called_bases']=='0',summaries[sample]
        assert summaries['host_only']['host_filtered_reads']=='0'
        (root/'full_validation.json').write_text(json.dumps(dict(passed=True,samples=list(summaries),
            positive_host_removed=1000,positive_assembly_input=6000,plasmid_detected=True,
            empty_target_samples_retained=True),indent=2)+'\n')
        print('PASS: full hybrid pipeline, read routing, plasmid recovery and zero-target sample retention')


if __name__=='__main__':main()
