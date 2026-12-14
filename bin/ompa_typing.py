#!/usr/bin/env python3
"""Full-CDS, reference-aware ompA genovar candidates with independent read verification.

This is a conservative experimental classifier, not an official allele scheme.
It runs alongside the legacy BLAST result; candidate and assigned calls differ.
"""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess

COMPLEMENT=str.maketrans('ACGTN','TGCAN')
SUMMARY_FIELDS='''ompa_typing_status ompa_genovar ompa_candidate_genovar ompa_reference_variant ompa_sequence_match ompa_best_references ompa_identity_percent ompa_callable_fraction ompa_locus_length ompa_diagnostic_sites ompa_diagnostic_sites_supported ompa_read_support_status ompa_informative_diagnostic_sites ompa_excluded_catalogue_sites ompa_locus_read_supported_fraction ompa_mixed_sites ompa_reference_review ompa_database_version ompa_database_sha256'''.split()


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def fasta(path,allow_empty=False):
    result={};name=None
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            parts=line[1:].split()
            if not parts or parts[0] in result:raise ValueError('Invalid FASTA identifier')
            name=parts[0];result[name]=''
        elif line.strip():
            if name is None:raise ValueError('FASTA sequence before header')
            result[name]+=line.strip().upper()
    if not result and not allow_empty:raise ValueError('Empty FASTA')
    if any(not s or set(s)-set('ACGTN') for s in result.values()):raise ValueError('Expected ACGTN DNA')
    return result


def database(directory):
    directory=Path(directory);sequences=fasta(directory/'ompa_references.fasta')
    with (directory/'ompa_manifest.tsv').open() as h:rows=list(csv.DictReader(h,delimiter='\t'))
    quarantined=fasta(directory/'ompa_quarantined.fasta',allow_empty=True)
    approved=[r for r in rows if r.get('status','approved')=='approved']
    review=[r for r in rows if r.get('status')=='quarantined']
    if len(approved)!=len(sequences) or {r['allele_id'] for r in approved}!=set(sequences) or len(review)!=len(quarantined) or {r['allele_id'] for r in review}!=set(quarantined):raise ValueError('ompA manifest/FASTA mismatch')
    for row in rows:
        seq={**sequences,**quarantined}[row['allele_id']]
        if set(seq)-set('ACGT') or len(seq)!=int(row['length']) or hashlib.sha256(seq.encode()).hexdigest()!=row['sequence_sha256']:
            raise ValueError('ompA reference checksum/length mismatch')
    required=set('A B Ba C D Da E F G H I Ia J Ja K L1 L2 L2a L2b L3'.split())
    if not required <= {r['genovar'] for r in approved}:raise ValueError('ompA panel lacks required competing genovars')
    provenance=json.loads((directory/'ompa_provenance.json').read_text())
    for name in ['ompa_references.fasta','ompa_manifest.tsv','ompa_quarantined.fasta']:
        if provenance['files'][name]!=sha(directory/name):raise ValueError('ompA database provenance checksum mismatch')
    checksum=hashlib.sha256(''.join(sha(directory/n) for n in ['ompa_references.fasta','ompa_manifest.tsv','ompa_quarantined.fasta','ompa_provenance.json']).encode()).hexdigest()
    return sequences,{r['allele_id']:r for r in approved},dict(version=provenance['database_version'],sha256=checksum,provenance=provenance,quarantine_sequences=quarantined,quarantine_metadata={r['allele_id']:r for r in review})


def alignment(reference,query):
    from Bio.Align import PairwiseAligner, substitution_matrices
    matrix=substitution_matrices.Array('ACGTN',dims=2)
    for a in 'ACGTN':
        for b in 'ACGTN':matrix[a,b]=0 if 'N' in (a,b) else 2 if a==b else -3
    aligner=PairwiseAligner();aligner.mode='global';aligner.match_score=2;aligner.mismatch_score=-3
    aligner.open_gap_score=-8;aligner.extend_gap_score=-1;aligner.substitution_matrix=matrix
    matched=aligner.align(reference,query)[0]
    points=list(zip(*matched.coordinates)) if hasattr(matched,'coordinates') else list(matched.path)
    states={};matches=mismatches=gaps=0;excluded=set()
    for (a,c),(b,d) in zip(points,points[1:]):
        a,b,c,d=map(int,[a,b,c,d])
        if b-a and d-c:
            if b-a!=d-c:raise ValueError('Unexpected DNA alignment block')
            for r,q in zip(range(a,b),range(c,d)):
                states[q]=reference[r]
                if query[q] in 'ACGT':
                    matches+=reference[r]==query[q];mismatches+=reference[r]!=query[q]
        else:
            gaps+=max(b-a,d-c)
            excluded.update(range(max(0,c-10),min(len(query),d+10)))
    denominator=matches+mismatches+gaps
    return dict(states=states,excluded=excluded,matches=matches,mismatches=mismatches,gaps=gaps,
        edits=mismatches+gaps,identity=matches/denominator if denominator else 0)


def discover(psl,queries,chromosomes):
    hits=[]
    for line in Path(psl).read_text().splitlines():
        fields=line.split('\t')
        if len(fields)!=21:raise ValueError('Expected header-free BLAT PSL')
        if fields[9] not in queries or fields[13] not in chromosomes:raise ValueError('Unexpected PSL sequence')
        query=queries[fields[9]];chromosome=chromosomes[fields[13]];length=len(chromosome)
        qsize,qstart,qend=map(int,fields[10:13]);tsize,start,end=map(int,fields[14:17])
        if qsize!=len(query) or tsize!=2*length or not 0<=start<end<=tsize or not 0<=qstart<qend<=qsize:
            raise ValueError('PSL/FASTA coordinates disagree')
        if end-start>length:continue
        matches,mismatches,repeats,unknown=map(int,fields[:4])
        identity=(matches+repeats)/max(1,matches+mismatches+repeats+unknown)
        sizes=[int(v) for v in fields[18].strip(',').split(',')]
        if len(sizes)!=int(fields[17]) or any(v<=0 for v in sizes):raise ValueError('Invalid PSL blocks')
        if identity<.85 or sum(sizes)/qsize<.5:continue
        sequence=(chromosome*2)[start:end];strand=fields[8]
        if strand=='-':sequence=sequence.translate(COMPLEMENT)[::-1]
        elif strand!='+':raise ValueError('Expected DNA PSL strand')
        full=qstart==0 and qend==qsize and sum(sizes)/qsize>=.85
        # Differently annotated allele termini cannot extend beyond the first in-frame stop.
        if full and sequence.startswith('ATG'):
            for offset in range(3,len(sequence)-2,3):
                if sequence[offset:offset+3] in ['TAA','TAG','TGA']:
                    actual=offset+3
                    if strand=='-':start=end-actual
                    end=start+actual;sequence=sequence[:actual];break
        hits.append(dict(target=fields[13],start=start%length,span=len(sequence),strand=strand,sequence=sequence,
            full=full,query=fields[9],score=matches+repeats-mismatches-5*(int(fields[4])+int(fields[6])),identity=identity))
    if not hits:return None,'NO_LOCUS'
    exact=[h for h in hits if h['full'] and h['sequence'] in queries.values()]
    rank=lambda h:(h['full'],h['identity'],h['score'])
    selected=exact or [h for h in hits if rank(h)==max(map(rank,hits))]
    candidates={(h['target'],h['start'],h['span'],h['strand'],h['sequence']):h for h in selected}
    if len(candidates)>1:return None,'MULTIPLE_OR_AMBIGUOUS_LOCI'
    return next(iter(candidates.values())),'LOCATED'


def candidate(sequence,full,references,metadata,min_callable=.95,min_identity=.99):
    comparisons={id:alignment(ref,sequence) for id,ref in references.items()}
    by_group=defaultdict(list)
    for id,row in metadata.items():by_group[row['genovar']].append(id)
    distances={group:min(comparisons[id]['edits'] for id in ids) for group,ids in by_group.items()}
    best=min(distances.values());groups=sorted(g for g,d in distances.items() if d==best)
    closest=sorted(id for id,a in comparisons.items() if a['edits']==best)
    exact=sorted(id for id,s in references.items() if s==sequence)
    fraction=sum(sequence.count(b) for b in 'ACGT')/len(sequence)
    identity=max(comparisons[id]['identity'] for id in closest)
    result=dict(status='CANDIDATE',candidate_genovar=groups[0] if len(groups)==1 else '',
        callable_fraction=fraction,identity=identity,closest=closest,exact=exact,diagnostics=[],pair_diagnostics={},window_support=[])
    if not full or fraction<min_callable:
        result['status']='PARTIAL_LOCUS'
    if len(groups)!=1 and result['status']=='CANDIDATE':
        result['status']='AMBIGUOUS_GENOVAR'
    # Uncurated frameshifts, premature stops and weak full-locus matches are not forced to a type.
    stops=[i for i in range(3,len(sequence)-2,3) if sequence[i:i+3] in ['TAA','TAG','TGA']]
    if result['status']=='CANDIDATE' and (identity<min_identity or len(sequence)%3 or sequence[:3] not in ['ATG','NNN'] or len(stops)!=1 or stops[-1]!=len(sequence)-3):
        result['status']='DIVERGENT_OR_RECOMBINANT_CANDIDATE'
    group=groups[0];result['screen_genovar']=group
    # A diagnostic site must separate all catalog alleles in the two genovars.
    for other,ids in by_group.items():
        if other==group:continue
        sites=[]
        excluded=set().union(*(comparisons[id]['excluded'] for id in by_group[group]+ids))
        for position in range(len(sequence)):
            if position in excluded:continue
            own={comparisons[id]['states'].get(position,'-') for id in by_group[group]}
            alternatives={comparisons[id]['states'].get(position,'-') for id in ids}
            if own<=set('ACGT') and alternatives<=set('ACGT') and own.isdisjoint(alternatives):
                sites.append(dict(position=position,own=sorted(own),alternative=sorted(alternatives),competitor=other))
        result['pair_diagnostics'][other]=sites
    result['diagnostics']=sorted({s['position'] for sites in result['pair_diagnostics'].values() for s in sites})
    # Window disagreement is a mosaic screen, not proof of recombination. Exact curated alleles bypass it.
    if not exact and result['status']=='CANDIDATE':
        for number in range(4):
            start=number*len(sequence)//4;end=(number+1)*len(sequence)//4
            if sum(b in 'ACGT' for b in sequence[start:end])<40:continue
            edits={g:min(sum(sequence[p] in 'ACGT' and comparisons[id]['states'].get(p,'-')!=sequence[p]
                for p in range(start,end)) for id in ids) for g,ids in by_group.items()}
            ordered=sorted(edits,key=lambda g:(edits[g],g))
            if len(ordered)>1 and edits[ordered[1]]-edits[ordered[0]]>=2:
                result['window_support'].append(dict(window=number,genovar=ordered[0],edits=edits[ordered[0]]))
        if len({w['genovar'] for w in result['window_support']})>1:
            result['status']='DIVERGENT_OR_RECOMBINANT_CANDIDATE'
    return result


def locate(args):
    references,metadata,info=database(args.database);chromosomes=fasta(args.consensus)
    targets={f'target_{i}':seq for i,seq in enumerate(chromosomes.values())}
    names=dict(zip(targets,chromosomes))
    Path('ompa.target.fasta').write_text(''.join('>'+id+'\n'+seq*2+'\n' for id,seq in targets.items()))
    Path('ompa.queries.fasta').write_text(''.join('>'+id+'\n'+seq+'\n' for id,seq in references.items()))
    if any(any(b in seq for b in 'ACGT') for seq in chromosomes.values()):
        subprocess.run(['blat','-noHead','-fine','-minIdentity=85','ompa.target.fasta','ompa.queries.fasta','ompa.psl'],check=True)
        hit,status=discover('ompa.psl',references,targets)
    else:
        hit,status=None,'NO_CALLABLE_SEQUENCE'
    data=dict(sample=args.sample,database=info,location=None,analysis=dict(status=status),references=metadata,
        thresholds=dict(min_callable_fraction=args.min_callable,min_identity=args.min_identity))
    bed=[]
    if hit:
        hit['contig']=names[hit['target']];hit['chromosome_length']=len(targets[hit['target']]);data['location']=hit
        data['analysis']=candidate(hit['sequence'],hit['full'],references,metadata,args.min_callable,args.min_identity)
        reviewed=[id for id,seq in info['quarantine_sequences'].items() if seq==hit['sequence']]
        if reviewed:data['analysis'].update(status='REFERENCE_LABEL_REVIEW_REQUIRED',quarantine_matches=reviewed)
        start=hit['start'];end=start+hit['span'];length=hit['chromosome_length']
        bed=[(hit['contig'],start,min(end,length))]
        if end>length:bed.append((hit['contig'],0,end-length))
    Path(args.sample+'.ompa.location.json').write_text(json.dumps(data,indent=2)+'\n')
    Path(args.sample+'.ompa.locus.fasta').write_text('>'+args.sample+'_ompA\n'+hit['sequence']+'\n' if hit else '')
    Path(args.sample+'.ompa.bed').write_text(''.join('\t'.join(map(str,row))+'\n' for row in bed))
    Path('has_locus.txt').write_text('true' if hit else 'false')


def pileup_counts(bases,reference):
    forward=Counter();reverse=Counter();offset=0
    while offset<len(bases):
        base=bases[offset]
        if base=='^':offset+=2;continue
        if base=='$':offset+=1;continue
        if base in '+-':
            match=re.match(r'\d+',bases[offset+1:])
            if not match:raise ValueError('Malformed pileup indel')
            offset+=1+len(match.group())+int(match.group());continue
        if base in '.,':(forward if base=='.' else reverse)[reference.upper()]+=1
        elif base.upper() in 'ACGTN':(forward if base.isupper() else reverse)[base.upper()]+=1
        elif base not in '*#<>':raise ValueError('Unexpected pileup symbol')
        offset+=1
    return forward,reverse


def read_evidence(path,location):
    evidence={};length=location['chromosome_length']
    for line in Path(path).read_text().splitlines():
        fields=line.split('\t')
        if len(fields)<6:raise ValueError('Expected six-column samtools pileup')
        contig,position,reference,depth,bases,qualities=fields[:6]
        if contig!=location['contig']:raise ValueError('Pileup contains a different locus contig')
        genomic=int(position)-1;offset=(genomic-location['start'])%length
        if offset>=location['span']:continue
        forward,reverse=pileup_counts(bases,reference)
        if location['strand']=='-':
            offset=location['span']-1-offset
            forward,reverse=(Counter({b.translate(COMPLEMENT):n for b,n in reverse.items()}),
                             Counter({b.translate(COMPLEMENT):n for b,n in forward.items()}))
        evidence[offset]=dict(forward=dict(forward),reverse=dict(reverse))
    return evidence


def base_support(sequence, position, evidence):
    counts=evidence.get(position,{})
    forward=Counter(counts.get('forward',{}));reverse=Counter(counts.get('reverse',{}));total=forward+reverse
    depth=sum(total[b] for b in 'ACGT')
    fraction=total[sequence[position]]/depth if depth and sequence[position] in 'ACGT' else 0
    return forward,reverse,total,depth,fraction


def verify(analysis,sequence,evidence,min_depth=5,min_af=.8,min_sites=2,min_fraction=.9,mixed_min_sites=3,
           sample_aware=True,min_locus_fraction=.95,details=None):
    """Verify sample DNA separately from the catalogue alleles used for discrimination.

    A well-supported novel base is not evidence for its prototype allele. Remove that
    marker from the comparison, preserving the original minimum number of markers.
    Missing/uncertain bases remain in the denominator; mixed screens use all markers.
    """
    failures=[];supported=set();mixed=set();excluded=set();informative=set();comparisons=[]
    locus_supported=sum(sequence[p] in 'ACGT' and depth>=min_depth and fraction>=min_af
        for p in range(len(sequence)) for _,_,_,depth,fraction in [base_support(sequence,p,evidence)])
    locus_fraction=locus_supported/max(1,len(sequence))
    for competitor,sites in analysis['pair_diagnostics'].items():
        good=[];minor=[];removed=[]
        for site in sites:
            pos=site['position'];forward,reverse,total,depth,sample_fraction=base_support(sequence,pos,evidence)
            own=sum(total[b] for b in site['own']);other=sum(total[b] for b in site['alternative'])
            novel=(sample_aware and sequence[pos] in 'ACGT' and sequence[pos] not in site['own']
                   and depth>=min_depth and sample_fraction>=min_af)
            if novel:
                removed.append(dict(position=pos,sample_base=sequence[pos],catalogue_bases=site['own'],
                    depth=depth,sample_fraction=sample_fraction,reason='SUPPORTED_SAMPLE_VARIANT_NOT_GENOVAR_MARKER'))
                excluded.add(pos)
            else:
                informative.add(pos)
                if depth>=min_depth and sequence[pos] in site['own'] and own/depth>=min_af:
                    good.append(pos);supported.add(pos)
            # Do not let sample-specific marker exclusion suppress mixed evidence.
            if depth>=max(min_depth,10) and .15<=other/depth<=.85 and sum(forward[b] for b in site['alternative'])>=2 and sum(reverse[b] for b in site['alternative'])>=2:
                minor.append(pos)
        if len(minor)>=mixed_min_sites:mixed.update(minor)
        available=len(sites)-len(removed)
        required=min(min_sites,len(sites)) # Based on the ORIGINAL catalogue comparison.
        comparison=dict(competitor=competitor,catalogue_sites=len(sites),available=available,
                        supported=len(good),required=required,excluded=removed)
        comparisons.append(comparison)
        if not available or len(good)<required or len(good)/available<min_fraction:
            failures.append({k:v for k,v in comparison.items() if k!='excluded'})
    if details is not None:
        details.update(sample_aware_markers=sample_aware,locus_bases=len(sequence),
            locus_supported_bases=locus_supported,locus_supported_fraction=locus_fraction,
            min_locus_supported_fraction=min_locus_fraction,informative_sites=len(informative),
            excluded_sites=len(excluded),comparisons=comparisons)
    if mixed:return 'MIXED_GENOVAR_EVIDENCE','',len(supported),len(mixed),failures
    if analysis['status']!='CANDIDATE':return analysis['status'],'',len(supported),0,failures
    if locus_fraction<min_locus_fraction:return 'INSUFFICIENT_LOCUS_READ_SUPPORT','',len(supported),0,failures
    if failures:return 'INSUFFICIENT_DIAGNOSTIC_READ_SUPPORT','',len(supported),0,failures
    return ('EXACT_REFERENCE_MATCH' if analysis['exact'] else 'SUPPORTED_GENOVAR'),analysis['candidate_genovar'],len(supported),0,[]


def finalize(args):
    data=json.loads(Path(args.location).read_text())
    if data['sample']!=args.sample:raise ValueError('ompA sample mismatch')
    analysis=data['analysis'];location=data['location'];status=analysis['status'];genovar='';supported=mixed=0;failures=[];validation={}
    if location:
        evidence=read_evidence(args.pileup,location)
        status,genovar,supported,mixed,failures=verify(analysis,location['sequence'],evidence,args.min_depth,args.min_af,args.min_sites,args.min_fraction,args.mixed_min_sites,
            sample_aware=not getattr(args,'catalogue_markers_only',False),
            min_locus_fraction=data['thresholds'].get('min_callable_fraction',.95),details=validation)
        data['read_evidence']=evidence;data['diagnostic_failures']=failures;data['read_validation']=validation
    exact=analysis.get('exact',[]);closest=analysis.get('closest',[])
    variants=sorted({data['references'][id]['variant_label'] for id in exact})
    row=dict(sample=args.sample,ompa_typing_status=status,ompa_genovar=genovar,
        ompa_candidate_genovar=analysis.get('candidate_genovar',''),ompa_reference_variant=';'.join(variants),
        ompa_sequence_match='QUARANTINED_REFERENCE_SEQUENCE' if analysis.get('quarantine_matches') else 'EXACT_REFERENCE_SEQUENCE' if exact else 'UNREGISTERED_SEQUENCE' if location else '',
        ompa_best_references=';'.join(closest),ompa_identity_percent=100*analysis['identity'] if 'identity' in analysis else '',
        ompa_callable_fraction=analysis.get('callable_fraction',''),ompa_locus_length=location['span'] if location else '',
        ompa_diagnostic_sites=len(analysis.get('diagnostics',[])),ompa_diagnostic_sites_supported=supported,
        ompa_read_support_status='PASS' if genovar else 'MIXED_EVIDENCE' if mixed else 'NOT_ASSESSED' if analysis['status']!='CANDIDATE' else 'INSUFFICIENT',
        ompa_informative_diagnostic_sites=validation.get('informative_sites',0),
        ompa_excluded_catalogue_sites=validation.get('excluded_sites',0),
        ompa_locus_read_supported_fraction=validation.get('locus_supported_fraction',''),
        ompa_mixed_sites=mixed,ompa_reference_review=';'.join(analysis.get('quarantine_matches',[])),ompa_database_version=data['database']['version'],ompa_database_sha256=data['database']['sha256'])
    data['summary']=row
    data['thresholds'].update(min_read_depth=args.min_depth,min_allele_fraction=args.min_af,
        min_diagnostic_sites=args.min_sites,min_diagnostic_fraction=args.min_fraction,mixed_min_sites=args.mixed_min_sites,
        sample_aware_markers=not getattr(args,'catalogue_markers_only',False),
        min_locus_supported_fraction=data['thresholds'].get('min_callable_fraction',.95),
        mixed_min_depth=10,mixed_min_fraction=.15,mixed_max_fraction=.85,mixed_min_strand_reads=2)
    data['interpretation']='Experimental full-CDS reference classification with independent sample-sequence and diagnostic read verification. Strongly supported sample variants are excluded from catalogue-marker comparisons without reducing their original minimum marker count; missing evidence remains required. Mixed screening retains all catalogue markers. No official allele numbers are assigned. Exact sequence match alone does not verify a single infection. Partial, divergent/mosaic, ambiguous or inadequately supported candidates receive no assigned genovar. The mosaic/mixed screens require independent confirmation. Compare with the separately retained legacy BLAST call.'
    Path(args.sample+'.ompa.typing.json').write_text(json.dumps(data,indent=2)+'\n')
    with Path(args.sample+'.ompa.typing.tsv').open('w',newline='') as h:
        writer=csv.DictWriter(h,fieldnames=['sample']+SUMMARY_FIELDS,delimiter='\t');writer.writeheader();writer.writerow(row)


def main():
    parser=argparse.ArgumentParser(description=__doc__);sub=parser.add_subparsers(dest='command',required=True)
    locate_parser=sub.add_parser('locate')
    for name in ['sample','consensus','database']:locate_parser.add_argument('--'+name,required=True)
    locate_parser.add_argument('--min-callable',type=float,default=.95);locate_parser.add_argument('--min-identity',type=float,default=.99)
    final=sub.add_parser('finalize')
    for name in ['sample','location','pileup']:final.add_argument('--'+name,required=True)
    final.add_argument('--min-depth',type=int,default=5);final.add_argument('--min-af',type=float,default=.8)
    final.add_argument('--min-sites',type=int,default=2);final.add_argument('--min-fraction',type=float,default=.9)
    final.add_argument('--catalogue-markers-only',action='store_true',help='Disable sample-aware marker eligibility')
    final.add_argument('--mixed-min-sites',type=int,default=3)
    args=parser.parse_args();{'locate':locate,'finalize':finalize}[args.command](args)


if __name__=='__main__':main()
