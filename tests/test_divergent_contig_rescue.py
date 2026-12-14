#!/usr/bin/env python3
"""Novel sequence, minority mixtures, coverage and anchor/provenance safeguards."""
import argparse
import copy
import importlib.util
import json
from pathlib import Path
import random
import os
import shutil
import subprocess
import tempfile
import unittest
from collections import Counter

BIN=Path(__file__).resolve().parents[1]/'bin'
def module(name):
 spec=importlib.util.spec_from_file_location(name,BIN/(name+'.py'));m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
rescue=module('divergent_contig_rescue');hybrid=module('hybrid_reference')

class ValidationTests(unittest.TestCase):
 def setUp(self):
  self.seq=('ACGT'*650)[:2500];ref=list(self.seq)
  for i in range(600,1900,100):ref[i]='T' if self.seq[i]!='T' else 'A'
  self.ref=''.join(ref);cs='';start=0
  for i,(a,b) in enumerate(zip(self.ref,self.seq)):
   if a!=b:
    if i>start:cs+='='+self.seq[start:i]
    cs+='*'+a.lower()+b.lower();start=i+1
  cs+='='+self.seq[start:]
  self.p=dict(sequence=self.seq,reference=self.ref,paf='c\t2500\t0\t2500\t+\tr\t2500\t0\t2500\t2400\t2500\t60\tcs:Z:'+cs)
  self.sam='\n'.join('read%s\t0\tcandidate\t%s\t60\t150M\t*\t0\t0\t*\t*'%(i+start,start+1) for start in [450,1950] for i in range(6))
 def evidence(self,alt=90,ref=10,depth=100):
  evidence={label:{} for label in ['all','strict']}
  for q,base in enumerate(self.seq):
   for label in evidence:
    evidence[label]['candidate',q]=Counter({base:int(depth*alt/(alt+ref))})
    evidence[label]['reference',q]=Counter({self.ref[q]:depth-int(depth*alt/(alt+ref))})
  return evidence
 def test_novel_divergent_majority(self):self.assertTrue(rescue.assess(self.p,self.evidence(),self.sam)['accepted'])
 def test_minority_rejected(self):self.assertFalse(rescue.assess(self.p,self.evidence(20,80),self.sam)['accepted'])
 def test_uncertain_mixture_rejected(self):self.assertFalse(rescue.assess(self.p,self.evidence(60,40),self.sam)['accepted'])
 def test_no_reads_rejected(self):self.assertFalse(rescue.assess(self.p,self.evidence(depth=0),self.sam)['accepted'])
 def test_no_boundary_links(self):self.assertFalse(rescue.assess(self.p,self.evidence(),'')['accepted'])
 def test_shared_low_mapq_cannot_support_diagnostics(self):
  evidence=self.evidence();evidence['strict']={};self.assertFalse(rescue.assess(self.p,evidence,self.sam)['accepted'])
 def test_pileup_indels_and_flags(self):self.assertEqual(rescue.pileup_counts('^F.,+2aaA-1t$*','C'),Counter(C=2,A=1,other=1))
 def test_reverse_collinear_anchors(self):
  left=dict(qstart=0,qend=500,target='r',strand='-',tstart=2000,tend=2500);right=dict(qstart=2000,qend=2500,target='r',strand='-',tstart=0,tend=500)
  self.assertEqual(len(list(rescue.bridge_pairs([left,right],[]))),1)
 def test_inverted_or_wrong_target_flanks(self):
  left=dict(qstart=0,qend=500,target='r',strand='+',tstart=0,tend=500);right=dict(qstart=2000,qend=2500,target='r',strand='-',tstart=2000,tend=2500)
  self.assertEqual(list(rescue.bridge_pairs([left,right],[])),[])
  right.update(strand='+',target='other');self.assertEqual(list(rescue.bridge_pairs([left,right],[])),[])
 def test_already_covered_not_rescued(self):
  left=dict(qstart=0,qend=500,target='r',strand='+',tstart=0,tend=500);right=dict(qstart=2000,qend=2500,target='r',strand='+',tstart=2000,tend=2500)
  self.assertEqual(list(rescue.bridge_pairs([left,right],[(0,2500)])),[])
 def test_provenance_rejects_stale_dna(self):
  import base64
  f=self.p['paf'].split('\t');payload=dict(schema='ct-read-validated-bridge-v1',paf_sha256=rescue.sha(self.p['paf']),contig_sha256='wrong',reference_sha256=rescue.sha(self.ref))
  f.append('rv:Z:'+base64.urlsafe_b64encode(json.dumps(payload).encode()).decode())
  with self.assertRaises(ValueError):hybrid.validated_bridge(f,{'r':self.ref},{'c':self.seq})

class NativeEndToEnd(unittest.TestCase):
 def test_missing_template_novel_majority_and_minority(self):
  minimap=os.environ.get('CT_MINIMAP2') or shutil.which('minimap2')
  if not minimap or not Path(minimap).exists():self.skipTest('Native minimap2 fixture unavailable')
  rng=random.Random(7419);reference=''.join(rng.choice('ACGT') for _ in range(12000));sample=list(reference)
  for p in range(4500,6000,5):sample[p]=rng.choice([b for b in 'ACGT' if b!=sample[p]])
  sample=''.join(sample)
  with tempfile.TemporaryDirectory(prefix='ct-novel-bridge-') as tmp:
   root=Path(tmp);rescue.write_fasta(root/'reference.fasta',{'novel_template':reference});rescue.write_fasta(root/'contigs.fasta',{'novel_contig':sample[3000:7500]})
   with (root/'normal.paf').open('w') as out:subprocess.run([minimap,'-x','asm20','-c','--cs=long','--secondary=no',str(root/'reference.fasta'),str(root/'contigs.fasta')],stdout=out,stderr=subprocess.DEVNULL,check=True)
   def call(command):subprocess.run(['python3',str(BIN/'divergent_contig_rescue.py')]+command,cwd=root,check=True)
   call(['propose','--contigs','contigs.fasta','--reference','reference.fasta','--paf','normal.paf','--output','proposals.json','--minimap2',minimap])
   proposals=json.loads((root/'proposals.json').read_text());self.assertEqual(len(proposals),1)
   for label,fraction,expected in [('majority',.95,True),('minority',.2,False),('single',1,True)]:
    with (root/'r1.fq').open('w') as r1,(root/'r2.fq').open('w') as r2:
     for i in range(3000):
      seq=sample if rng.random()<fraction else reference;start=rng.randrange(2500,7500);length=rng.randrange(280,450)
      one=seq[start:start+150];two=seq[start+length-150:start+length].translate(rescue.DNA)[::-1]
      r1.write('@read%s/1\n%s\n+\n%s\n'%(i,one,'I'*150));r2.write('@read%s/2\n%s\n+\n%s\n'%(i,two,'I'*150))
    reads=['r1.fq'] if label=='single' else ['r1.fq','r2.fq']
    call(['validate','--proposals','proposals.json','--reference','reference.fasta','--paf','normal.paf','--reads']+reads+['--output',label+'.paf','--report',label+'.json'])
    report=json.loads((root/(label+'.json')).read_text());self.assertEqual(report['accepted'],int(expected),report)
    if expected:
     for line in (root/(label+'.paf')).read_text().splitlines():
      if '\trv:Z:' in line:self.assertTrue(hybrid.validated_bridge(line.split('\t'),{'novel_template':reference},{'novel_contig':sample[3000:7500]}))

   rescue.write_fasta(root/'contigs.fasta',{'novel_contig':sample[3000:7500].translate(rescue.DNA)[::-1]})
   with (root/'normal.paf').open('w') as out:subprocess.run([minimap,'-x','asm20','-c','--cs=long','--secondary=no',str(root/'reference.fasta'),str(root/'contigs.fasta')],stdout=out,stderr=subprocess.DEVNULL,check=True)
   call(['propose','--contigs','contigs.fasta','--reference','reference.fasta','--paf','normal.paf','--output','reverse.json','--minimap2',minimap])
   reversed_proposals=json.loads((root/'reverse.json').read_text());self.assertEqual(len(reversed_proposals),1);self.assertEqual(reversed_proposals[0]['strand'],'-')
   rescue.write_fasta(root/'reference.fasta',{'duplicated_template':reference+'ACGT'*100+reference})
   with (root/'normal.paf').open('w') as out:subprocess.run([minimap,'-x','asm20','-c','--cs=long','--secondary=no',str(root/'reference.fasta'),str(root/'contigs.fasta')],stdout=out,stderr=subprocess.DEVNULL,check=True)
   call(['propose','--contigs','contigs.fasta','--reference','reference.fasta','--paf','normal.paf','--output','ambiguous.json','--minimap2',minimap])
   self.assertEqual(json.loads((root/'ambiguous.json').read_text()),[])

if __name__=='__main__':unittest.main()
