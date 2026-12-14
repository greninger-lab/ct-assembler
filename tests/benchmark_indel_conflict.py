import argparse,json,csv,subprocess,concurrent.futures,importlib.util
from pathlib import Path
parser=argparse.ArgumentParser(description='Check dominant two-strand conflicts at protected indel flanks using retained pipeline outputs.')
parser.add_argument('--run',type=Path,required=True)
parser.add_argument('--workdir',type=Path,required=True)
args=parser.parse_args()
RUN=args.run.resolve();OUT=args.workdir.resolve();OUT.mkdir(parents=True,exist_ok=True)
HELPER=Path(__file__).resolve().parents[1]/'bin/consensus_confidence.py'
def cmd(arguments):
    return subprocess.run(list(map(str,arguments)),stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,check=True).stdout
spec=importlib.util.spec_from_file_location('confidence',HELPER);cf=importlib.util.module_from_spec(spec);spec.loader.exec_module(cf)
def check(sample):
 folder=OUT/sample;folder.mkdir(exist_ok=True);ref=RUN/'assembly/hybrid'/(sample+'.hybrid.fasta');variants=RUN/'assembly/variants'/(sample+'.filtered.vcf.gz');bam=RUN/'assembly/bam'/(sample+'.final.bam');orig=RUN/'assembly/deletion_resolution'/(sample+'.deletion_resolved_mask.bed');rescue=RUN/'assembly/gap_filling'/(sample+'.gap_filled_positions.bed');gvcf=RUN/'assembly/confidence'/(sample+'.confidence.g.vcf.gz')
 with (folder/'commands.log').open('w') as log:
  args=['python3',HELPER,'prepare','--sample',sample,'--reference',ref,'--variants',variants,'--gvcf',gvcf,'--mask',orig,'--rescued',rescue,'--min-gq','20','--min-depth','5','--min-fraction','0.6','--indel-flank','10','--min-variant-quality','30','--min-mapping-quality','20','--min-base-quality','20']
  subprocess.run(list(map(str,args)),cwd=folder,stdout=log,stderr=log,check=True)
  bed=folder/(sample+'.confidence_indel_flank_sites.bed');text=cmd(['samtools','mpileup','-A','-B','-Q','20','-q','20','--ff','0xF04','-d','100000','-f',ref,'-l',bed,bam]) if bed.stat().st_size else ''
 (folder/'indel_flanks.pileup').write_text(text);prepared=json.loads((folder/'confidence_prepared.json').read_text());hits=[]
 for line in text.splitlines():
  f=line.split('\t');counts,indels=cf.pileup_counts(f[4],f[2].upper())
  if cf.indel_flank_conflict(f[4],f[2].upper(),counts,indels,prepared):
   forwards,reverses=cf.pileup_allele_strands(f[4],f[2].upper());hits.append(dict(sample=sample,chrom=f[0],hybrid_position=int(f[1]),hybrid_base=f[2],counts=dict(counts),indels=indels,forward=dict(forwards),reverse=dict(reverses)))
 (folder/'conflicts.json').write_text(json.dumps(hits,indent=2));print(sample,'assessed',prepared['protected_indel_flank_bases'],'conflicts',len(hits),flush=True)
 return dict(sample=sample,protected_indel_flank_bases=prepared['protected_indel_flank_bases'],conflicts=hits)
if __name__=='__main__':
 samples=sorted(p.name.split('.confidence.g.vcf.gz')[0] for p in (RUN/'assembly/confidence').glob('*.confidence.g.vcf.gz'));rr=[]
 with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
  for r in pool.map(check,samples):rr.append(r)
 (OUT/'results.json').write_text(json.dumps(rr,indent=2));print('TOTAL',len(rr),'conflicts',sum(len(x['conflicts']) for x in rr))
