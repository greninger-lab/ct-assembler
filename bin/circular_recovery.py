#!/usr/bin/env python3
"""Validate masked chromosome-boundary bases on a rotated reference.

Existing alternate alleles and their neighborhoods are never replaced. Reads
come from the deduplicated/subsampled BAM; when FASTQs are supplied, both mates
of those same templates are recovered before remapping.
"""
import argparse
from collections import Counter, defaultdict
import gzip
import hashlib
import importlib.util
from itertools import zip_longest
import json
from pathlib import Path
import subprocess
import sys

COMP = str.maketrans('ACGTRYSWKMBDHVN', 'TGCAYRSWMKVHDBN')


def name(value):
    return value.split()[0].removesuffix('/1').removesuffix('/2')


def fastq_records(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as handle:
        while True:
            lines = [handle.readline() for _ in range(4)]
            if not lines[0]:
                if any(lines):
                    raise ValueError('Malformed FASTQ')
                return
            if (not lines[0].startswith('@') or not lines[0][1:].strip() or not lines[2].startswith('+') or
                    len(lines[1].strip()) != len(lines[3].strip()) or not lines[3].strip()):
                raise ValueError('Malformed or truncated FASTQ')
            yield lines


def select_reads(selected, output, first=None, second=None):
    paired = singles = 0
    names = {name(key) for key in selected}
    with Path(output+'_1.fastq').open('w') as one, Path(output+'_2.fastq').open('w') as two, Path(output+'_single.fastq').open('w') as single:
        if not selected:
            return 0, 0
        if first and second:
            for a, b in zip_longest(fastq_records(first), fastq_records(second)):
                if a is None or b is None or name(a[0][1:]) != name(b[0][1:]):
                    raise ValueError('FASTQ mates do not match')
                if name(a[0][1:]) in names:
                    one.writelines(a); two.writelines(b); paired += 1
        elif first:
            for a in fastq_records(first):
                if name(a[0][1:]) in names:
                    single.writelines(a); singles += 1
        else:
            for key, reads in sorted(selected.items()):
                if 1 in reads and 2 in reads:
                    one.writelines(reads[1]); two.writelines(reads[2]); paired += 1
                else:
                    for lines in reads.values():
                        single.writelines(lines); singles += 1
    return paired, singles


def prepare(args, c):
    refs = c.fasta(args.reference)
    if len(refs) != 1:
        raise ValueError('Circular recovery requires one chromosome')
    chrom, sequence = next(iter(refs.items()))
    length = len(sequence)
    if args.window < 1 or 4*args.window > length:
        raise ValueError('Circular recovery window exceeds chromosome context')
    mask = c.load_bed(args.mask, refs)
    before = c.load_bed(args.preconfidence_mask, refs) if args.preconfidence_mask else mask
    candidates = {p for p, value in enumerate(mask[chrom]) if value and min(p, length-1-p) < args.window}
    blocked = c.load_bed(args.rejected, refs)
    for record in c.records(args.variants, args.sample):
        ch, start, end = c.interval(record, refs)
        left, right = max(0, start-args.indel_flank), min(length, end+args.indel_flank)
        blocked[ch][left:right] = b'\x01'*(right-left)
    for record in c.records(args.source_gvcf, args.sample):
        gt = record['format'].get('GT', '.')
        if gt not in ('0', '.') and (c.gq(record) or 0) >= args.min_gq:
            ch, start, end = c.interval(record, refs, use_end=True)
            blocked[ch][start:end] = b'\x01'*(end-start)
    candidates = {p for p in candidates if not blocked[chrom][p] and sequence[p] in 'ACGT'}
    offset = length//2
    rotated = sequence[offset:]+sequence[:offset]
    rotated_id = 'circular_'+args.sample
    prefix = args.sample+'.circular'
    Path(prefix+'.fasta').write_text('>'+rotated_id+'\n'+rotated+'\n')
    Path(prefix+'.dict').write_text('@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:'+rotated_id+'\tLN:'+str(length)+'\tM5:'+hashlib.md5(rotated.encode()).hexdigest()+'\n')
    selected = defaultdict(dict)
    if candidates:
        Path(prefix+'.selection.bed').write_text(f'{chrom}\t0\t{2*args.window}\n{chrom}\t{length-2*args.window}\t{length}\n')
        output = subprocess.check_output(['samtools', 'view', '-M', '-P', '-L', prefix+'.selection.bed', '-F', '0xF04', str(args.bam)], text=True)
        for line in output.splitlines():
            fields = line.split('\t')
            key, flag = fields[0], int(fields[1])
            mate = 1 if flag & 64 else 2 if flag & 128 else 0
            dna, quality = fields[9], fields[10]
            if dna == '*' or quality == '*':
                continue
            if flag & 16:
                dna, quality = dna.translate(COMP)[::-1], quality[::-1]
            if mate in selected[key]:
                raise ValueError('Duplicate primary alignment for one template mate')
            selected[key][mate] = ['@'+key+'\n', dna+'\n', '+\n', quality+'\n']
    pairs, singles = select_reads(selected, prefix, args.reads_1, args.reads_2)
    intervals = {rotated_id: bytearray(length)}
    for position in candidates:
        intervals[rotated_id][(position-offset) % length] = 1
    c.write_bed(prefix+'.sites.bed', intervals)
    info = dict(sample=args.sample,chromosome=chrom,length=length,offset=offset,rotated_id=rotated_id,
        reference_sha256=hashlib.sha256(sequence.encode()).hexdigest(),mask_sha256=hashlib.sha256(Path(args.mask).read_bytes()).hexdigest(),
        window=args.window,candidates=sorted(candidates),confidence_candidates=sorted(p for p in candidates if not before[chrom][p]),
        selected_templates=len(selected),selected_read_pairs=pairs,selected_single_reads=singles,
        read_source='trimmed_fastq_mates' if args.reads_1 else 'retained_bam_reads',
        min_gq=args.min_gq,min_depth=args.min_depth,min_fraction=args.min_fraction)
    Path(prefix+'.prepare.json').write_text(json.dumps(info,indent=2)+'\n')


def validate(args, c):
    info = json.loads(Path(args.prepared).read_text())
    refs = c.fasta(args.reference)
    if args.sample != info['sample'] or set(refs) != {info['chromosome']}:
        raise ValueError('Circular recovery sample/reference mismatch')
    chrom = info['chromosome']; sequence = refs[chrom]; length = len(sequence); offset = info['offset']
    if (length != info['length'] or hashlib.sha256(sequence.encode()).hexdigest()!=info['reference_sha256'] or
            hashlib.sha256(Path(args.mask).read_bytes()).hexdigest()!=info['mask_sha256']):
        raise ValueError('Circular recovery inputs changed after preparation')
    rotated_refs = c.fasta(args.rotated_reference)
    if rotated_refs != {info['rotated_id']: sequence[offset:]+sequence[:offset]}:
        raise ValueError('Rotated chromosome sequence differs')
    candidates = set(info['candidates']); confident = set(); conflicted = set()
    for record in c.records(args.gvcf, args.sample):
        ch, start, end = c.interval(record, rotated_refs, use_end=True)
        if ch != info['rotated_id']:
            raise ValueError('Unexpected circular GVCF contig')
        good = record['format'].get('GT')=='0' and (c.gq(record) or 0)>=info['min_gq']
        for position in range(start,end):
            original = (position+offset) % length
            if original in candidates:
                (confident if good else conflicted).add(original)
    confident -= conflicted
    mask = c.load_bed(args.mask, refs); rescued = set(); observed = set(); reasons = Counter()
    with Path(args.sample+'.circular_support.tsv').open('w') as out:
        out.write('sample\tchrom\tposition_1based\treference\tdepth\treference_support\treference_fraction\tindel_fraction\tstatus\n')
        for line in sys.stdin:
            fields = line.rstrip('\n').split('\t')
            if len(fields)<6 or fields[0]!=info['rotated_id']:
                raise ValueError('Malformed circular pileup')
            rp = int(fields[1])-1
            if not 0 <= rp < length:
                raise ValueError('Circular pileup outside reference')
            position = (rp+offset) % length
            if position not in candidates or position in observed:
                raise ValueError('Unexpected or duplicate circular pileup position')
            observed.add(position)
            reference = sequence[position]
            if fields[2].upper()!=reference:
                raise ValueError('Circular pileup reference differs')
            counts, indels = c.pileup_counts(fields[4],reference) if int(fields[3]) else (Counter(),0)
            total = sum(counts.values()); support = counts[reference]
            fraction = support/total if total else 0; indel_fraction = indels/total if total else 0
            reason = ('LOW_OR_ALTERNATE_GVCF' if position not in confident else
                'INSUFFICIENT_DEPTH' if total<info['min_depth'] or support<info['min_depth'] else
                'ALLELE_OR_INDEL_CONFLICT' if fraction<info['min_fraction'] or indel_fraction>1-info['min_fraction'] else 'RECOVERED')
            reasons[reason] += 1
            if reason=='RECOVERED':
                if not mask[chrom][position]:
                    raise ValueError('Recovery attempted at an unmasked position')
                mask[chrom][position]=0;rescued.add(position)
            out.write(f'{args.sample}\t{chrom}\t{position+1}\t{reference}\t{total}\t{support}\t{fraction:.6f}\t{indel_fraction:.6f}\t{reason}\n')
    reasons['MISSING_PILEUP'] = len(candidates-observed)
    c.write_bed(args.sample+'.circular_mask.bed',mask)
    restored = c.flags(refs)
    for position in rescued:restored[chrom][position]=1
    c.write_bed(args.sample+'.circular_rescued.bed',restored)
    metrics = dict(sample=args.sample,circular_recovery_status='COMPLETE' if candidates else 'NOT_NEEDED',
        circular_recovery_candidates=len(candidates),circular_recovered_bases=len(rescued),
        circular_recovered_confidence_bases=len(rescued & set(info['confidence_candidates'])),
        circular_final_mask_bases=sum(map(sum,mask.values())),circular_recovery_rejections=dict(reasons),
        circular_recovery_read_source=info['read_source'],circular_selected_templates=info['selected_templates'],
        circular_selected_read_pairs=info['selected_read_pairs'],circular_selected_single_reads=info['selected_single_reads'],
        interpretation='Only masked reference bases near the original circular boundary are restored with rotated-reference GVCF confidence and read support. Existing/rejected alternate alleles and their flanks remain protected; this does not establish circular completeness.')
    Path(args.sample+'.circular_recovery.json').write_text(json.dumps(metrics,indent=2)+'\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command',required=True)
    prep = sub.add_parser('prepare')
    for field in ('sample','reference','variants','rejected','source-gvcf','mask','bam'):
        prep.add_argument('--'+field,required=True)
    prep.add_argument('--preconfidence-mask');prep.add_argument('--reads-1');prep.add_argument('--reads-2')
    prep.add_argument('--window',type=int,default=1000);prep.add_argument('--indel-flank',type=int,default=10)
    prep.add_argument('--min-gq',type=int,default=20);prep.add_argument('--min-depth',type=int,default=5);prep.add_argument('--min-fraction',type=float,default=.8)
    valid = sub.add_parser('validate')
    for field in ('sample','reference','rotated-reference','prepared','mask','gvcf'):
        valid.add_argument('--'+field,required=True)
    empty = sub.add_parser('empty-gvcf');empty.add_argument('--sample',required=True);empty.add_argument('--reference',required=True);empty.add_argument('--output',required=True)
    header = sub.add_parser('sam-header');header.add_argument('--sample',required=True);header.add_argument('--reference',required=True)
    for p in (prep,valid,empty,header):p.add_argument('--confidence-helper',default=str(Path(__file__).with_name('consensus_confidence.py')))
    args = parser.parse_args()
    spec=importlib.util.spec_from_file_location('confidence',args.confidence_helper);c=importlib.util.module_from_spec(spec);spec.loader.exec_module(c)
    if args.command=='prepare':
        if args.min_depth<1 or not .5<args.min_fraction<=1 or not 0<=args.min_gq<=99 or args.indel_flank<0 or (args.reads_2 and not args.reads_1):
            parser.error('Invalid circular recovery thresholds or FASTQs')
        prepare(args,c)
    elif args.command=='validate':validate(args,c)
    elif args.command=='sam-header':
        refs=c.fasta(args.reference);print('@HD\tVN:1.6\tSO:unsorted')
        for ch,seq in refs.items():print(f'@SQ\tSN:{ch}\tLN:{len(seq)}')
        print(f'@RG\tID:{args.sample}\tSM:{args.sample}\tPL:ILLUMINA')
    else:
        refs=c.fasta(args.reference)
        with gzip.open(args.output,'wt') as h:
            h.write('##fileformat=VCFv4.2\n')
            for ch,seq in refs.items():h.write(f'##contig=<ID={ch},length={len(seq)}>\n')
            h.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+args.sample+'\n')


if __name__=='__main__':main()
