#!/usr/bin/env python3
"""Refine low-depth consensus masks using contig and read evidence, including shared repeats.

Only reference-matching bases can be rescued. Low-MAPQ evidence is accepted only
where contig tiles or validated reference self-alignments identify equivalent
repeat bases, including complex tandem repeats when enabled. Copy-specific
differences, contig disagreements and rejected variant spans remain masked.
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
import math
from pathlib import Path
import re
import sys

CS = re.compile(r'(:\d+|=[A-Za-z]+|\*[A-Za-z]{2}|\+[A-Za-z]+|-[A-Za-z]+)')
COMP = str.maketrans('ACGTRYSWKMBDHVN', 'TGCAYRSWMKVHDBN')


def fasta(path):
    records, name = {}, None
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            name = line[1:].split()[0]
            if name in records:
                raise ValueError('Duplicate FASTA ID')
            records[name] = []
        elif line.strip():
            if name is None:
                raise ValueError('Sequence before FASTA header')
            records[name].append(line.strip().upper())
    return {name: ''.join(parts) for name, parts in records.items()}


def bed_positions(path):
    result = set()
    for line in Path(path).read_text().splitlines():
        if not line.strip() or line.startswith('#'):
            continue
        name, start, end = line.split('\t')[:3]
        result.update((name, pos) for pos in range(int(start), int(end)))
    return result


def write_bed(path, positions):
    with Path(path).open('w') as handle:
        start = stop = name = None
        for chrom, pos in sorted(positions):
            if name == chrom and stop == pos:
                stop += 1
            else:
                if name is not None:
                    handle.write(f'{name}\t{start}\t{stop}\n')
                name, start, stop = chrom, pos, pos + 1
        if name is not None:
            handle.write(f'{name}\t{start}\t{stop}\n')


def tiles(args):
    if args.step < 1 or args.size < args.step or args.min_length < 1:
        raise ValueError('Invalid tile size/step/minimum length')
    with Path(f'{args.sample}.gap_tiles.fasta').open('w') as handle:
        for index, (name, sequence) in enumerate(fasta(args.contigs).items()):
            if len(sequence) < args.min_length:
                continue
            starts = list(range(0, max(1, len(sequence) - args.size + 1), args.step))
            if len(sequence) > args.size and starts[-1] != len(sequence) - args.size:
                starts.append(len(sequence) - args.size)
            for start in starts:
                part = sequence[start:start + args.size]
                handle.write(f'>tile_{index}_{start}\n{part}\n')


def pairs(fields, references, queries):
    """Validated (query position, target position, oriented base) pairs from minimap2 cs."""
    qname, qlen, qstart, qend, strand, chrom, tlen, start, end = fields[:9]
    qlen, qstart, qend, tlen, start, end = map(int, (qlen, qstart, qend, tlen, start, end))
    reference, query = references[chrom], queries[qname]
    if qlen != len(query) or tlen != len(reference) or not (0 <= qstart < qend <= qlen and 0 <= start < end <= tlen):
        raise ValueError('PAF/FASTA coordinates disagree')
    query = query[qstart:qend]
    if strand == '-':
        query = query.translate(COMP)[::-1]
    elif strand != '+':
        raise ValueError('Invalid PAF strand')
    tags = {tag.split(':', 2)[0]: tag.split(':', 2)[2] for tag in fields[12:]}
    cs = tags.get('cs', '')
    tokens = CS.findall(cs)
    if not tokens or ''.join(tokens) != cs:
        raise ValueError('Expected complete minimap2 cs tags')
    qi, ti, result, blocked = 0, start, [], set()
    for token in tokens:
        op, value = token[0], token[1:].upper()
        if op in ':=*':
            size = 1 if op == '*' else int(value) if op == ':' else len(value)
            target_part, query_part = reference[ti:ti + size], query[qi:qi + size]
            if (op in ':=' and (target_part != query_part or (op == '=' and target_part != value))) or (
                    op == '*' and (target_part != value[0] or query_part != value[1])):
                raise ValueError('PAF bases disagree with FASTA')
            for offset, base in enumerate(query_part):
                qpos = qstart + qi + offset if strand == '+' else qend - 1 - qi - offset
                # Reference alleles are oriented to the original query for comparing copies.
                refbase = reference[ti + offset]
                oriented_ref = refbase if strand == '+' else refbase.translate(COMP)
                result.append((qpos, chrom, ti + offset, base, oriented_ref))
            qi += size
            ti += size
        elif op == '+':
            if query[qi:qi + len(value)] != value:
                raise ValueError('PAF insertion disagrees with FASTA')
            blocked.update((chrom, pos) for pos in range(max(0, ti - 5), min(tlen, ti + 6)))
            qi += len(value)
        elif op == '-':
            if reference[ti:ti + len(value)] != value:
                raise ValueError('PAF deletion disagrees with FASTA')
            blocked.update((chrom, pos) for pos in range(max(0, ti - 5), min(tlen, ti + len(value) + 5)))
            ti += len(value)
    if qi != len(query) or ti != end:
        raise ValueError('PAF cs span disagrees with coordinates')
    return result, blocked


def tandem_alignment(fields, references):
    """Recognize long, complex tandem units rather than simple local shifts.

    This validates repeated base equivalence, not the number of repeat copies.
    Copy-specific mismatches and indels are excluded by the shared graph below.
    """
    qstart, qend, start, end = map(int, (fields[2], fields[3], fields[7], fields[8]))
    period = abs(qstart - start)
    if not (50 <= period <= 2000 and min(qend-qstart, end-start) >= max(200, period)
            and int(fields[9])/max(1,int(fields[10])) >= .95):
        return False
    sequence = references[fields[0]][min(qstart,start):min(qstart,start)+period]
    if len(sequence)!=period or set(sequence)-set('ACGT'):
        return False
    counts=Counter(sequence)
    entropy=-sum((n/period)*math.log2(n/period) for n in counts.values())
    kmers={sequence[i:i+7] for i in range(period-6)}
    return entropy>=1.5 and len(kmers)>=20


def reference_repeat_evidence(references, paf, low, conflicts, min_alignment, min_identity, tandem=False):
    """Discover same-strand repeats; propagate exclusions to every linked copy."""
    partners = defaultdict(set)
    standard_positions = set()
    for line in Path(paf).read_text().splitlines():
        fields = line.split('\t')
        if len(fields) < 12:
            raise ValueError('Malformed reference-repeat PAF')
        if fields[0] not in references or fields[5] not in references:
            raise ValueError('Unknown reference-repeat sequence ID')
        if fields[4] != '+' or fields[0] != fields[5]:
            continue
        overlap=max(int(fields[2]),int(fields[7])) < min(int(fields[3]),int(fields[8]))
        if overlap:
            if not tandem or not tandem_alignment(fields,references):
                continue
        elif (int(fields[10]) < min_alignment or
              int(fields[9])/max(1,int(fields[10])) < min_identity):
            continue
        mapped, blocked = pairs(fields, references, references)
        conflicts.update(blocked)
        chrom = fields[0]
        for qpos, target, pos, base, refbase in mapped:
            query_key, target_key = (chrom, qpos), (target, pos)
            partners[query_key].add(target_key)
            partners[target_key].add(query_key)
            if not overlap:
                standard_positions.update((query_key,target_key))
            if base not in 'ACGT' or base != refbase:
                conflicts.update((query_key, target_key))
        # pairs() excludes target indels/flanks. Protect the query side too,
        # including inserted bases that have no aligned target counterpart.
        tags = {tag.split(':', 2)[0]: tag.split(':', 2)[2] for tag in fields[12:]}
        qpos, qlen = int(fields[2]), int(fields[1])
        for token in CS.findall(tags['cs']):
            op, value = token[0], token[1:]
            if op == '+':
                conflicts.update((chrom, p) for p in range(max(0, qpos - 5), min(qlen, qpos + len(value) + 5)))
                qpos += len(value)
            elif op == '-':
                conflicts.update((chrom, p) for p in range(max(0, qpos - 5), min(qlen, qpos + 6)))
            else:
                qpos += 1 if op == '*' else int(value) if op == ':' else len(value)
    # A mismatch or rejected variant in any equivalent copy vetoes the whole
    # linked position, including third copies and original contig candidates.
    pending = list(conflicts & partners.keys())
    while pending:
        key = pending.pop()
        for other in partners[key]:
            if other not in conflicts:
                conflicts.add(other)
                pending.append(other)
    return {key: 'reference_repeat' if key in standard_positions else 'reference_tandem_repeat'
            for key in partners if key in low and key not in conflicts and references[key[0]][key[1]] in 'ACGT'}


def variant_positions(path, references):
    """Keep reference-repeat rescue separate from accepted alternate alleles."""
    result = set()
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as handle:
        for line in handle:
            if line.startswith('#') or not line.strip():
                continue
            fields = line.split('\t')
            if len(fields) < 5 or fields[0] not in references:
                raise ValueError('Malformed accepted variant or unknown reference')
            chrom, start = fields[0], int(fields[1]) - 1
            end = start + len(fields[3])
            if not 0 <= start < end <= len(references[chrom]):
                raise ValueError('Accepted variant outside reference')
            if references[chrom][start:end] != fields[3].upper():
                raise ValueError('Accepted variant REF differs from reference')
            indel = any(len(alt) != len(fields[3]) for alt in fields[4].split(','))
            left, right = (max(0, start-5), min(len(references[chrom]), end+5)) if indel else (start, end)
            result.update((chrom, pos) for pos in range(left, right))
    return result


def candidates(args):
    references, queries = fasta(args.reference), fasta(args.tiles)
    low = bed_positions(args.low_depth)
    excluded = bed_positions(args.rejected)
    grouped = defaultdict(list)
    for line in Path(args.paf).read_text().splitlines():
        fields = line.split('\t')
        if len(fields) < 12:
            raise ValueError('Malformed PAF')
        if fields[0] not in queries or fields[5] not in references:
            raise ValueError('Unknown PAF sequence ID')
        if int(fields[10]) >= args.min_alignment and int(fields[9]) / max(1, int(fields[10])) >= args.min_identity:
            grouped[fields[0]].append(fields)
    evidence, conflicts = {}, set(excluded)
    for qname, records in grouped.items():
        placements = defaultdict(list)
        for fields in records:
            mapped, blocked = pairs(fields, references, queries)
            conflicts.update(blocked & low)
            for qpos, chrom, pos, base, refbase in mapped:
                placements[qpos].append((chrom, pos, base, refbase, int(fields[11])))
                if (chrom, pos) in low and base != references[chrom][pos]:
                    conflicts.add((chrom, pos))
        for qpos, copies in placements.items():
            distinct = {(chrom, pos) for chrom, pos, _, _, _ in copies}
            shared = len(distinct) > 1 and len({ref for _, _, _, ref, _ in copies}) == 1
            for chrom, pos, base, refbase, mapq in copies:
                key = chrom, pos
                if key not in low or base not in 'ACGT' or base != references[chrom][pos]:
                    continue
                if shared:
                    evidence[key] = 'shared_repeat'
                elif mapq >= args.min_mapq:
                    evidence.setdefault(key, 'unique_contig')
                # Any difference between homologous reference copies is unresolved.
                if len(distinct) > 1 and not shared:
                    conflicts.add(key)
    repeat_paf = getattr(args, 'reference_repeats', None)
    if repeat_paf:
        accepted_variants = getattr(args, 'variants', None)
        if accepted_variants:
            conflicts.update(variant_positions(accepted_variants, references))
        repeated = reference_repeat_evidence(references, repeat_paf, low, conflicts,
                                             args.min_alignment, args.min_identity, getattr(args,'tandem_repeats',False))
        for key, kind in repeated.items():
            if evidence.get(key) != 'shared_repeat':
                evidence[key] = kind
    evidence = {key: value for key, value in evidence.items() if key not in conflicts}
    for kind in ['shared_repeat', 'unique_contig']:
        write_bed(f'{kind}.bed', {key for key, value in evidence.items() if value == kind or (kind == 'shared_repeat' and value in ('reference_repeat','reference_tandem_repeat'))})
    write_bed('reference_repeat_candidates.bed', {key for key, value in evidence.items() if value in ('reference_repeat','reference_tandem_repeat')})
    write_bed('tandem_repeat_candidates.bed', {key for key, value in evidence.items() if value == 'reference_tandem_repeat'})
    Path('gap_candidates.json').write_text(json.dumps({f'{chrom}:{pos}': kind for (chrom, pos), kind in sorted(evidence.items())}) + '\n')


def pileup_counts(bases, reference):
    counts, indels = Counter(), 0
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
            match = re.match(r'\d+', bases[offset + 1:])
            if not match:
                raise ValueError('Malformed pileup indel')
            size = int(match.group())
            offset += 1 + len(match.group()) + size
            indels += 1
            continue
        if base in '.,':
            counts[reference] += 1
        elif base.upper() in 'ACGTN':
            counts[base.upper()] += 1
        elif base in '*#<>':
            counts['other'] += 1
        else:
            raise ValueError('Unexpected pileup base: ' + base)
        offset += 1
    return counts, indels


def refine(args):
    references = fasta(args.reference)
    mask, low, rejected = bed_positions(args.mask), bed_positions(args.low_depth), bed_positions(args.rejected)
    evidence = json.loads(Path(args.candidates).read_text())
    rescued, reasons = {}, Counter()
    for line in sys.stdin:
        fields = line.rstrip('\n').split('\t')
        if len(fields) < 6:
            raise ValueError('Malformed mpileup output')
        chrom, pos = fields[0], int(fields[1]) - 1
        key = chrom, pos
        kind = evidence.get(f'{chrom}:{pos}')
        if not kind or key not in mask or key not in low or key in rejected:
            continue
        reference = references[chrom][pos]
        if fields[2].upper() != reference:
            raise ValueError('Pileup reference differs from FASTA')
        counts, indels = pileup_counts(fields[4], reference)
        depth = sum(counts.values())
        support = counts[reference]
        if reference not in 'ACGT' or depth < args.min_depth or support < args.min_depth:
            reasons['insufficient_depth'] += 1
        elif support / depth < args.min_fraction or indels / depth > 1 - args.min_fraction:
            reasons['ambiguous_read_or_indel_evidence'] += 1
        else:
            rescued[key] = kind
    refined = mask - set(rescued)
    write_bed(f'{args.sample}.gap_filled_mask.bed', refined)
    write_bed(f'{args.sample}.gap_filled_positions.bed', set(rescued))
    metadata = dict(sample=args.sample, gap_fill_status='COMPLETE', gap_filled_bases=len(rescued),
        gap_filled_repeat_bases=sum(kind in ('shared_repeat', 'reference_repeat', 'reference_tandem_repeat') for kind in rescued.values()),
        gap_filled_reference_repeat_bases=sum(kind in ('reference_repeat','reference_tandem_repeat') for kind in rescued.values()),
        gap_filled_tandem_repeat_bases=sum(kind == 'reference_tandem_repeat' for kind in rescued.values()),
        gap_fill_tandem_repeat_candidates=sum(kind == 'reference_tandem_repeat' for kind in evidence.values()),
        gap_fill_reference_repeat_candidates=sum(kind in ('reference_repeat','reference_tandem_repeat') for kind in evidence.values()),
        gap_fill_candidate_sources=dict(Counter(evidence.values())),
        gap_filled_unique_bases=sum(kind == 'unique_contig' for kind in rescued.values()),
        gap_fill_remaining_masked_bases=len(refined), gap_fill_candidate_bases=len(evidence),
        gap_fill_rejected_reasons=dict(reasons), gap_fill_min_depth=args.min_depth,
        gap_fill_min_fraction=args.min_fraction,
        interpretation='Shared-repeat sequence is supported collectively; low-MAPQ reads do not resolve copy-specific variants or tandem repeat copy number')
    Path(f'{args.sample}.gap_fill.json').write_text(json.dumps(metadata, indent=2) + '\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    t = sub.add_parser('tiles')
    t.add_argument('--sample', required=True)
    t.add_argument('--contigs', required=True)
    t.add_argument('--size', type=int, default=2000)
    t.add_argument('--step', type=int, default=1000)
    t.add_argument('--min-length', type=int, default=500)
    c = sub.add_parser('candidates')
    for name in ['reference', 'tiles', 'paf', 'low-depth', 'rejected']:
        c.add_argument('--' + name, required=True)
    c.add_argument('--variants', help='Accepted variant VCF: exclude alternate spans and indel flanks from reference-repeat rescue')
    c.add_argument('--reference-repeats', help='Validated hybrid-reference self-alignment PAF')
    c.add_argument('--tandem-repeats', action='store_true', help='Rescue complex tandem-repeat bases using shared read evidence; retain the existing reference copy number')
    c.add_argument('--min-alignment', type=int, default=500)
    c.add_argument('--min-identity', type=float, default=0.99)
    c.add_argument('--min-mapq', type=int, default=20)
    r = sub.add_parser('refine')
    for name in ['sample', 'reference', 'mask', 'low-depth', 'rejected', 'candidates']:
        r.add_argument('--' + name, required=True)
    r.add_argument('--min-depth', type=int, default=5)
    r.add_argument('--min-fraction', type=float, default=0.9)
    args = parser.parse_args()
    if hasattr(args, 'min_depth') and (args.min_depth < 1 or not 0.5 < args.min_fraction <= 1):
        parser.error('Gap filling requires positive depth and an allele fraction >0.5 and <=1')
    {'tiles': tiles, 'candidates': candidates, 'refine': refine}[args.command](args)


if __name__ == '__main__':
    main()
