#!/usr/bin/env python3
"""Add confidence masks without replacing alleles or undoing repeat rescue.

Reference positions require haploid GVCF reference confidence and a dominant
read-supported allele. Accepted variants retain caller evidence. Indel flanks
use caller confidence, with a conservative two-strand allele-conflict veto.
"""
import argparse
from collections import Counter
import csv
import gzip
import json
import math
from pathlib import Path
import re
import sys


def fasta(path):
    records = {}
    name = None
    with Path(path).open() as handle:
        for line in handle:
            if line.startswith('>'):
                name = line[1:].split()[0]
                if name in records:
                    raise ValueError('Duplicate reference sequence ID')
                records[name] = []
            elif line.strip():
                if name is None:
                    raise ValueError('Sequence before FASTA header')
                records[name].append(line.strip().upper())
    result = {name: ''.join(parts) for name, parts in records.items()}
    if not result or any(not sequence for sequence in result.values()):
        raise ValueError('Empty reference')
    return result


def flags(references):
    return {name: bytearray(len(sequence)) for name, sequence in references.items()}


def load_bed(path, references):
    result = flags(references)
    if not path:
        return result
    with Path(path).open() as handle:
        for line in handle:
            if not line.strip() or line.startswith('#'):
                continue
            chrom, start, end = line.split()[:3]
            start, end = int(start), int(end)
            if chrom not in result or not 0 <= start <= end <= len(result[chrom]):
                raise ValueError('BED interval outside reference')
            result[chrom][start:end] = b'\x01' * (end - start)
    return result


def write_bed(path, arrays):
    with Path(path).open('w') as handle:
        for chrom, array in arrays.items():
            start = None
            for position, value in enumerate(array):
                if value and start is None:
                    start = position
                elif not value and start is not None:
                    handle.write(f'{chrom}\t{start}\t{position}\n')
                    start = None
            if start is not None:
                handle.write(f'{chrom}\t{start}\t{len(array)}\n')


def records(path, sample):
    opener = gzip.open if str(path).endswith('.gz') else open
    header = False
    with opener(path, 'rt') as handle:
        for line in handle:
            if line.startswith('#CHROM'):
                fields = line.rstrip().split('\t')
                if len(fields) != 10 or fields[9] != sample:
                    raise ValueError('Expected exactly one matching VCF sample: ' + sample)
                header = True
            elif line.startswith('#') or not line.strip():
                continue
            else:
                fields = line.rstrip().split('\t')
                if not header or len(fields) != 10:
                    raise ValueError('Malformed VCF or missing sample header')
                info = dict(item.split('=', 1) if '=' in item else (item, '') for item in fields[7].split(';'))
                yield dict(chrom=fields[0],start=int(fields[1])-1,ref=fields[3].upper(),
                    alts=fields[4].upper().split(','),info=info,
                    qual=None if fields[5]=='.' else float(fields[5]),
                    format=dict(zip(fields[8].split(':'),fields[9].split(':'))))
    if not header:
        raise ValueError('Missing VCF sample header')


def interval(record, references, use_end=False):
    chrom, start = record['chrom'], record['start']
    end = int(record['info']['END']) if use_end and 'END' in record['info'] else start + len(record['ref'])
    if chrom not in references or not 0 <= start < end <= len(references[chrom]):
        raise ValueError('VCF interval outside reference')
    if references[chrom][start:start+len(record['ref'])] != record['ref']:
        raise ValueError('VCF reference allele differs from FASTA')
    return chrom, start, end


def gq(record):
    value = record['format'].get('GQ', '.')
    if value == '.':
        return None
    number = float(value)
    if not math.isfinite(number) or number < 0:
        raise ValueError('Invalid genotype quality')
    return number


def prepare(args):
    references = fasta(args.reference)
    mask = load_bed(args.mask, references)
    rescued = load_bed(args.rescued, references)
    if any(any(a and b for a, b in zip(mask[name], rescued[name])) for name in references):
        raise ValueError('Rescued bases overlap remaining mask')
    covered, near_indel, bad_variant = flags(references), flags(references), flags(references)
    accepted = 0
    for record in records(args.variants, args.sample):
        chrom, start, end = interval(record, references)
        gt = record['format'].get('GT', '.')
        if not gt.isdigit() or int(gt) < 1 or int(gt) > len(record['alts']):
            raise ValueError('Accepted VCF must contain a haploid alternate genotype')
        alt = record['alts'][int(gt)-1]
        if alt == '*':
            # Spanning-deletion placeholders do not introduce a new allele.
            continue
        if not alt or set(alt) - set('ACGTN'):
            raise ValueError('Unsupported symbolic consensus allele')
        quality = gq(record)
        covered[chrom][start:end] = b'\x01' * (end-start)
        if quality is None or quality < args.min_gq:
            bad_variant[chrom][start:end] = b'\x01' * (end-start)
        elif len(record['ref']) != len(alt):
            left, right = max(0,start-args.indel_flank), min(len(references[chrom]),end+args.indel_flank)
            near_indel[chrom][left:right] = b'\x01' * (right-left)
        accepted += 1
    # States: 0 missing, 1 high-confidence reference, 2 low/missing GQ,
    # 3 high-GQ alternate genotype, 4 inconsistent records, 5 missing genotype.
    state = flags(references)
    strong_alt = flags(references)
    for record in records(args.gvcf, args.sample):
        chrom, start, end = interval(record, references, use_end=True)
        quality, gt = gq(record), record['format'].get('GT', '.')
        valid_gt = gt.isdigit() and int(gt)<=len(record['alts'])
        value = 1 if gt == '0' and quality is not None and quality >= args.min_gq else 2 if quality is None or quality < args.min_gq else 3 if valid_gt else 5
        if valid_gt and int(gt)>0 and quality is not None and quality>=args.min_gq:
            alt=record['alts'][int(gt)-1]
            dp=record['format'].get('DP','.')
            ad=record['format'].get('AD','.').split(',')
            if (record['qual'] is not None and record['qual']>=args.min_variant_quality and
                    dp!='.' and len(ad)>int(gt) and ad[int(gt)]!='.' and
                    int(dp)>=args.min_depth and int(ad[int(gt)])/int(dp)>=args.min_fraction and
                    alt!='*' and not set(alt)-set('ACGTN')):
                strong_alt[chrom][start:end]=b'\x01'*(end-start)
        for position in range(start,end):
            if not covered[chrom][position]:
                old = state[chrom][position]
                state[chrom][position] = value if old in (0,value) else 4
    assess = flags(references)
    indel_assess = flags(references)
    reasons = Counter()
    preliminary_rejections = Path('confidence_preparation_rejections.tsv').open('w')
    def record_preparation_rejection(chrom,position,base,reason):
        preliminary_rejections.write(f'{chrom}\t{position}\t{position+1}\t{base}\t{reason}\t\t\t\t\t\n')
    protected = repeat_preserved = confident_variants = 0
    for chrom, sequence in references.items():
        for position, base in enumerate(sequence):
            if mask[chrom][position]:
                continue
            reason = None
            if covered[chrom][position]:
                # A passing alternate allele uses variant evidence, even if a
                # preceding repeat-rescue step also restored this position.
                if bad_variant[chrom][position]:
                    mask[chrom][position]=1
                    reasons['LOW_OR_MISSING_VARIANT_GQ']+=1
                    record_preparation_rejection(chrom,position,base,'LOW_OR_MISSING_VARIANT_GQ')
                else:
                    confident_variants+=1
                continue
            if rescued[chrom][position]:
                if strong_alt[chrom][position] and not near_indel[chrom][position]:
                    mask[chrom][position]=1
                    reasons['REPEAT_RESCUE_CONFLICTS_WITH_GVCF']+=1
                    record_preparation_rejection(chrom,position,base,'REPEAT_RESCUE_CONFLICTS_WITH_GVCF')
                else:
                    repeat_preserved += 1
                continue
            if base not in 'ACGT':
                reason = 'UNKNOWN_REFERENCE_BASE'
            elif state[chrom][position] == 0:
                reason = 'MISSING_GVCF_EVIDENCE'
            elif state[chrom][position] == 2:
                reason = 'LOW_OR_MISSING_REFERENCE_GQ'
            elif near_indel[chrom][position] and state[chrom][position] in (1,3):
                protected += 1
                assess[chrom][position] = 1
                indel_assess[chrom][position] = 1
                continue
            elif state[chrom][position] != 1:
                reason = 'UNRESOLVED_REFERENCE_GENOTYPE'
            else:
                assess[chrom][position] = 1
            if reason:
                mask[chrom][position] = 1
                reasons[reason] += 1
                record_preparation_rejection(chrom,position,base,reason)
    preliminary_rejections.close()
    indel_sites = args.sample+'.confidence_indel_flank_sites.bed'
    write_bed(indel_sites, indel_assess)
    write_bed('confidence_reference_sites.bed', assess)
    write_bed('confidence_pre_pileup_mask.bed', mask)
    Path('confidence_prepared.json').write_text(json.dumps(dict(sample=args.sample,
        original_mask=str(Path(args.mask).resolve()),reference=str(Path(args.reference).resolve()),
        assessed_reference_bases=sum(map(sum,assess.values())),accepted_variant_records=accepted,
        accepted_variant_reference_positions=confident_variants,protected_indel_flank_bases=protected,
        repeat_rescued_bases_preserved=repeat_preserved,preparation_rejection_reasons=dict(reasons),
        indel_flank_sites=indel_sites,indel_conflict_min_fraction=max(0.9,args.min_fraction),
        indel_conflict_min_strand_observations=2,
        min_gq=args.min_gq,min_depth=args.min_depth,min_fraction=args.min_fraction,
        min_mapping_quality=args.min_mapping_quality,min_base_quality=args.min_base_quality,
        indel_flank=args.indel_flank),indent=2)+'\n')


def pileup_counts(bases, reference):
    # Most reference sites have no indel annotation. Count these in C-backed
    # string operations instead of a Python loop over every read observation.
    cleaned = re.sub(r'\^.', '', bases).replace('$', '')
    if '+' not in cleaned and '-' not in cleaned:
        counts = Counter({reference: cleaned.count('.')+cleaned.count(',')})
        for base in 'ACGTN':
            counts[base] += cleaned.count(base)+cleaned.count(base.lower())
        counts['other'] = sum(cleaned.count(symbol) for symbol in '*#<>')
        if sum(counts.values()) != len(cleaned):
            raise ValueError('Unexpected or truncated pileup symbol')
        return Counter({base:number for base,number in counts.items() if number}),0
    counts, indels = Counter(), 0
    offset = 0
    while offset < len(bases):
        base = bases[offset]
        if base == '^':
            if offset+1 >= len(bases):
                raise ValueError('Truncated pileup mapping-quality marker')
            offset += 2
            continue
        if base == '$':
            offset += 1
            continue
        if base in '+-':
            match = re.match(r'\d+',bases[offset+1:])
            if not match:
                raise ValueError('Malformed pileup indel')
            size = int(match.group())
            end = offset+1+len(match.group())+size
            if size < 1 or end > len(bases):
                raise ValueError('Truncated pileup indel')
            offset = end
            indels += 1
            continue
        if base in '.,':
            counts[reference] += 1
        elif base.upper() in 'ACGTN':
            counts[base.upper()] += 1
        elif base in '*#<>':
            counts['other'] += 1
        else:
            raise ValueError('Unexpected pileup symbol')
        offset += 1
    return counts, indels


def pileup_allele_strands(bases, reference):
    """Count base observations by strand, skipping read markers and indel payloads."""
    forward, reverse = Counter(), Counter()
    offset = 0
    while offset < len(bases):
        base = bases[offset]
        if base == '^':
            offset += 2
            continue
        if base == '$':
            offset += 1
            continue
        if base in '+-':
            match = re.match(r'\d+', bases[offset+1:])
            if not match:
                raise ValueError('Malformed pileup indel')
            size = int(match.group())
            end = offset+1+len(match.group())+size
            if size < 1 or end > len(bases):
                raise ValueError('Truncated pileup indel')
            offset = end
            continue
        if base in '.,':
            (forward if base == '.' else reverse)[reference] += 1
        elif base in 'ACGTNacgtn':
            (forward if base.isupper() else reverse)[base.upper()] += 1
        elif base not in '*#<>':
            raise ValueError('Unexpected pileup symbol')
        offset += 1
    return forward, reverse


def indel_flank_conflict(bases, reference, counts, indels, prepared):
    """Veto a template base only for a dominant, two-strand opposing allele.

    This does not apply a replacement allele or reject low-depth/absent evidence.
    samtools handles overlapping mate observations before this assessment.
    """
    total = sum(counts.values())
    alternatives = [(counts.get(base,0),base) for base in 'ACGT' if base != reference]
    supporting, allele = max(alternatives)
    threshold = prepared['indel_conflict_min_fraction']
    if (not total or supporting < prepared['min_depth'] or
            supporting/total < threshold or indels/total > 1-threshold+1e-12):
        return False
    forward, reverse = pileup_allele_strands(bases, reference)
    minimum = prepared['indel_conflict_min_strand_observations']
    return forward[allele] >= minimum and reverse[allele] >= minimum


def finish(args):
    prepared = json.loads(Path(args.prepared).read_text())
    if args.sample != prepared['sample']:
        raise ValueError('Prepared confidence sample differs')
    references = fasta(args.reference)
    assess = load_bed(args.sites,references)
    indel_assess = load_bed(prepared.get('indel_flank_sites'),references)
    mask = load_bed(args.mask,references)
    original = load_bed(args.original_mask,references)
    seen = flags(references)
    reasons = Counter(prepared['preparation_rejection_reasons'])
    rejected_sites = Path(args.sample+'.confidence_rejections.tsv').open('w')
    rejected_sites.write('chrom\tstart_0based\tend\treference_base\treason\tusable_base_depth\ttotal_observations\treference_fraction\tindel_fraction\tallele_counts\n')
    with Path('confidence_preparation_rejections.tsv').open() as handle:
        for line in handle:
            rejected_sites.write(line)
    for line in sys.stdin:
        fields = line.rstrip('\n').split('\t')
        if len(fields) < 6:
            raise ValueError('Malformed pileup output')
        chrom, position = fields[0], int(fields[1])-1
        if chrom not in references or not 0 <= position < len(references[chrom]) or not assess[chrom][position]:
            raise ValueError('Pileup position is outside confidence assessment')
        if seen[chrom][position]:
            raise ValueError('Duplicate pileup position')
        seen[chrom][position] = 1
        reference = references[chrom][position]
        if fields[2].upper() != reference:
            raise ValueError('Pileup reference differs from FASTA')
        counts, indels = pileup_counts(fields[4],reference) if int(fields[3]) else (Counter(),0)
        base_depth = sum(counts.get(base,0) for base in 'ACGT')
        total = sum(counts.values())
        reason = None
        if indel_assess[chrom][position]:
            if indel_flank_conflict(fields[4],reference,counts,indels,prepared):
                reason = 'INDEL_FLANK_ALLELE_CONFLICT'
        elif base_depth < prepared['min_depth']:
            reason = 'INSUFFICIENT_USABLE_BASE_DEPTH'
        elif counts[reference]/total < prepared['min_fraction']:
            reason = 'REFERENCE_ALLELE_CONFLICT'
        elif indels/total > 1-prepared['min_fraction']:
            reason = 'UNRESOLVED_PILEUP_INDEL'
        if reason:
            mask[chrom][position] = 1
            reasons[reason] += 1
            fractions=f'{counts[reference]/total:.6f}\t{indels/total:.6f}' if total else '\t'
            alleles=','.join(f'{base}:{count}' for base,count in sorted(counts.items()) if count)
            rejected_sites.write(f'{chrom}\t{position}\t{position+1}\t{reference}\t{reason}\t{base_depth}\t{total}\t{fractions}\t{alleles}\n')
    for chrom, array in assess.items():
        for position, required in enumerate(array):
            if required and not seen[chrom][position] and not indel_assess[chrom][position]:
                mask[chrom][position] = 1
                reasons['MISSING_USABLE_PILEUP'] += 1
                rejected_sites.write(f'{chrom}\t{position}\t{position+1}\t{references[chrom][position]}\tMISSING_USABLE_PILEUP\t0\t0\t\t\t\n')
    rejected_sites.close()
    added = flags(references)
    for chrom, array in mask.items():
        for position, value in enumerate(array):
            added[chrom][position] = bool(value and not original[chrom][position])
    write_bed(args.sample+'.confidence_mask.bed',mask)
    write_bed(args.sample+'.confidence_added_mask.bed',added)
    result = dict(sample=args.sample,consensus_confidence_status='COMPLETE',
        consensus_confidence_added_mask_bases=sum(map(sum,added.values())),
        consensus_confidence_final_mask_bases=sum(map(sum,mask.values())),
        consensus_confidence_assessed_reference_bases=prepared['assessed_reference_bases'],
        consensus_confidence_repeat_rescued_bases_preserved=prepared['repeat_rescued_bases_preserved'],
        consensus_confidence_indel_flank_bases=prepared['protected_indel_flank_bases'],
        consensus_confidence_indel_flank_conflict_masked_bases=reasons['INDEL_FLANK_ALLELE_CONFLICT'],
        consensus_confidence_indel_conflict_min_fraction=prepared.get('indel_conflict_min_fraction',0.9),
        consensus_confidence_indel_conflict_min_strand_observations=prepared.get('indel_conflict_min_strand_observations',2),
        consensus_confidence_min_gq=prepared['min_gq'],
        consensus_confidence_min_depth=prepared['min_depth'],
        consensus_confidence_min_fraction=prepared['min_fraction'],
        consensus_confidence_min_mapping_quality=prepared['min_mapping_quality'],
        consensus_confidence_min_base_quality=prepared['min_base_quality'],
        consensus_confidence_rejection_reasons=dict(reasons),
        consensus_confidence_masked_low_gq=reasons['LOW_OR_MISSING_VARIANT_GQ']+reasons['LOW_OR_MISSING_REFERENCE_GQ'],
        consensus_confidence_masked_allele_conflict=reasons['REFERENCE_ALLELE_CONFLICT']+reasons['INDEL_FLANK_ALLELE_CONFLICT'],
        consensus_confidence_masked_insufficient_depth=reasons['INSUFFICIENT_USABLE_BASE_DEPTH'],
        consensus_confidence_masked_missing_evidence=reasons['MISSING_GVCF_EVIDENCE']+reasons['MISSING_USABLE_PILEUP'],
        consensus_confidence_masked_genotype_conflict=reasons['UNRESOLVED_REFERENCE_GENOTYPE']+reasons['REPEAT_RESCUE_CONFLICTS_WITH_GVCF'],
        consensus_confidence_masked_indel_evidence=reasons['UNRESOLVED_PILEUP_INDEL'],
        interpretation='Retained reference bases require GVCF confidence and allele support. Accepted variant evidence and indel flanks use caller confidence; indel flanks are masked when a dominant opposing base has two-strand support. Previously rescued repeat bases retain their separate collective evidence.')
    Path(args.sample+'.confidence.json').write_text(json.dumps(result,indent=2)+'\n')


def resolve_deletions(args):
    refs=fasta(args.reference);mask=load_bed(args.mask,refs);low=load_bed(args.low_depth,refs);rejected=load_bed(args.rejected,refs)
    changed=flags(refs);accepted=[];reasons=Counter()
    for record in records(args.variants,args.sample):
        chrom,start,end=interval(record,refs);gt=record['format'].get('GT','.')
        if not gt.isdigit() or not 1<=int(gt)<=len(record['alts']):continue
        alt=record['alts'][int(gt)-1];ref=record['ref']
        if len(alt)>=len(ref) or set(alt+ref)-set('ACGT'):continue
        quality=gq(record);dp=record['format'].get('DP','.');ad=record['format'].get('AD','.').split(',')
        if (quality is None or quality<args.min_gq or record['qual'] is None or record['qual']<args.min_variant_quality or
            dp=='.' or int(dp)<args.min_depth or len(ad)<=int(gt) or ad[int(gt)]=='.' or int(ad[int(gt)])/int(dp)<args.min_fraction):
            reasons['LOW_VARIANT_CONFIDENCE']+=1;continue
        prefix=0
        while prefix<min(len(ref),len(alt)) and ref[prefix]==alt[prefix]:prefix+=1
        suffix=0
        while suffix<min(len(ref)-prefix,len(alt)-prefix) and ref[-suffix-1]==alt[-suffix-1]:suffix+=1
        if len(alt)-prefix-suffix!=0:
            reasons['COMPLEX_ALLELE']+=1;continue
        a,b=start+prefix,end-suffix
        if any(rejected[chrom][start:end]):reasons['REJECTED_VARIANT_OVERLAP']+=1;continue
        if any(mask[chrom][p] for p in range(start,end) if not a<=p<b):
            reasons['MASKED_RETAINED_ANCHOR']+=1;continue
        eligible=[p for p in range(a,b) if mask[chrom][p] and low[chrom][p]]
        if any(mask[chrom][p] and not low[chrom][p] for p in range(a,b)):
            reasons['NON_DEPTH_MASK']+=1;continue
        for p in eligible:mask[chrom][p]=0;changed[chrom][p]=1
        if eligible:accepted.append(dict(chrom=chrom,start_0based=a,end=b,deleted_bases=b-a,removed_depth_masks=len(eligible),GQ=quality,DP=int(dp)))
    write_bed(args.sample+'.deletion_resolved_mask.bed',mask);write_bed(args.sample+'.deletion_resolved_positions.bed',changed)
    metrics=dict(sample=args.sample,deletion_mask_status='COMPLETE',deletion_resolved_mask_bases=sum(map(sum,changed.values())),
      deletion_resolved_variants=len(accepted),deletion_resolved_events=accepted,deletion_resolution_rejections=dict(reasons),
      interpretation='Zero depth inside an accepted deletion is expected. Only pure deletion cores meeting QUAL, GQ, depth and allele-fraction thresholds are unmasked; rejected variants and masked retained anchors prevent resolution.')
    Path(args.sample+'.deletion_resolution.json').write_text(json.dumps(metrics,indent=2)+'\n');return metrics


def merge_qc(args):
    result = dict(sample=args.sample,consensus_confidence_status='DISABLED',
        deletion_mask_status='DISABLED',deletion_resolved_mask_bases=0,deletion_resolved_variants=0,
        circular_recovery_status='DISABLED',circular_recovered_bases=0)
    for field in ('confidence','deletions','circular'):
        path = getattr(args,field)
        if not path:
            continue
        data=json.loads(Path(path).read_text())
        if data.get('sample')!=args.sample:
            raise ValueError('Consensus QC sample mismatch')
        result.update({key:value for key,value in data.items() if key!='interpretation'})
        result[field+'_interpretation']=data.get('interpretation','')
    if args.circular:
        result['consensus_confidence_final_mask_bases']=result['circular_final_mask_bases']
        added=result.get('consensus_confidence_added_mask_bases',0)-result.get('circular_recovered_confidence_bases',0)
        if added<0:
            raise ValueError('Circular recovery exceeds confidence-added mask')
        result['consensus_confidence_added_mask_bases']=added
        if getattr(args,'confidence_rejections',None) and getattr(args,'rescued',None):
            restored=set()
            for line in Path(args.rescued).read_text().splitlines():
                chrom,start,end=line.split()[:3]
                restored.update((chrom,p) for p in range(int(start),int(end)))
            recovered=Counter()
            with Path(args.confidence_rejections).open() as handle:
                for row in csv.DictReader(handle,delimiter='\t'):
                    if (row['chrom'],int(row['start_0based'])) in restored:
                        recovered[row['reason']]+=1
            if sum(recovered.values())!=result.get('circular_recovered_confidence_bases',0):
                raise ValueError('Circular recovery and confidence rejections do not reconcile')
            reasons=Counter(result.get('consensus_confidence_rejection_reasons',{}))
            for key,value in recovered.items():
                if reasons[key]<value:
                    raise ValueError('Recovered confidence reasons exceed original counts')
                reasons[key]-=value
            result['circular_recovered_confidence_reasons']=dict(recovered)
            result['consensus_confidence_rejection_reasons']=dict(reasons)
            result['consensus_confidence_masked_low_gq']=reasons['LOW_OR_MISSING_VARIANT_GQ']+reasons['LOW_OR_MISSING_REFERENCE_GQ']
            result['consensus_confidence_indel_flank_conflict_masked_bases']=reasons['INDEL_FLANK_ALLELE_CONFLICT']
            result['consensus_confidence_masked_allele_conflict']=reasons['REFERENCE_ALLELE_CONFLICT']+reasons['INDEL_FLANK_ALLELE_CONFLICT']
            result['consensus_confidence_masked_insufficient_depth']=reasons['INSUFFICIENT_USABLE_BASE_DEPTH']
            result['consensus_confidence_masked_missing_evidence']=reasons['MISSING_GVCF_EVIDENCE']+reasons['MISSING_USABLE_PILEUP']
            result['consensus_confidence_masked_genotype_conflict']=reasons['UNRESOLVED_REFERENCE_GENOTYPE']+reasons['REPEAT_RESCUE_CONFLICTS_WITH_GVCF']
            result['consensus_confidence_masked_indel_evidence']=reasons['UNRESOLVED_PILEUP_INDEL']
    Path(args.sample+'.consensus_qc.json').write_text(json.dumps(result,indent=2)+'\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command',required=True)
    prep = sub.add_parser('prepare')
    for name in ['sample','reference','variants','gvcf','mask']:
        prep.add_argument('--'+name,required=True)
    prep.add_argument('--rescued')
    prep.add_argument('--min-gq',type=int,default=20)
    prep.add_argument('--min-depth',type=int,default=5)
    prep.add_argument('--min-fraction',type=float,default=0.8)
    prep.add_argument('--indel-flank',type=int,default=10)
    prep.add_argument('--min-variant-quality',type=float,default=30)
    prep.add_argument('--min-mapping-quality',type=int,default=20)
    prep.add_argument('--min-base-quality',type=int,default=20)
    end = sub.add_parser('finish')
    for name in ['sample','reference','prepared','sites','mask','original-mask']:
        end.add_argument('--'+name,required=True)
    deletion=sub.add_parser('deletions')
    for name in ['sample','reference','variants','mask','low-depth','rejected']:
        deletion.add_argument('--'+name,required=True)
    deletion.add_argument('--min-gq',type=int,default=20)
    deletion.add_argument('--min-depth',type=int,default=5)
    deletion.add_argument('--min-fraction',type=float,default=.8)
    deletion.add_argument('--min-variant-quality',type=float,default=30)
    merging=sub.add_parser('merge')
    merging.add_argument('--sample',required=True)
    for name in ['confidence','deletions','circular','confidence-rejections','rescued']:
        merging.add_argument('--'+name)
    args = parser.parse_args()
    if args.command in ('prepare','deletions') and (not 0 <= args.min_gq <= 99 or args.min_depth < 1 or
            not 0.5 < args.min_fraction <= 1 or getattr(args,'indel_flank',0) < 0):
        parser.error('Invalid confidence thresholds')
    {'prepare':prepare,'finish':finish,'deletions':resolve_deletions,'merge':merge_qc}[args.command](args)


if __name__=='__main__':
    main()
