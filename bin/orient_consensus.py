#!/usr/bin/env python3
"""Rotate/reverse-complement a consensus to a common chromosome's origin and strand.

Alignment uses a doubled consensus to permit origin-spanning matches. DNA and
masking are preserved exactly; unresolved origins are explicitly reported.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re

COMP = str.maketrans('ACGTRYSWKMBDHVN', 'TGCAYRSWMKVHDBN')
CS = re.compile(r'(:\d+|=[A-Za-z]+|\*[A-Za-z]{2}|\+[A-Za-z]+|-[A-Za-z]+)')


def fasta(path):
    records, name = {}, None
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            name = line[1:].split()[0]
            if name in records:
                raise ValueError('Duplicate FASTA identifier: ' + name)
            records[name] = []
        elif line.strip():
            if name is None:
                raise ValueError('Sequence before FASTA header')
            records[name].append(line.strip().upper())
    records = {name: ''.join(parts) for name, parts in records.items()}
    if not records or any(not sequence or set(sequence) - set('ACGTRYSWKMBDHVN') for sequence in records.values()):
        raise ValueError('Expected nonempty IUPAC DNA FASTA records')
    return records


def write_fasta(path, records):
    with Path(path).open('w') as handle:
        for name, sequence in records.items():
            handle.write('>' + name + '\n')
            for offset in range(0, len(sequence), 80):
                handle.write(sequence[offset:offset + 80] + '\n')


def prepare(args):
    references, records = fasta(args.reference), fasta(args.consensus)
    reference_name = max(references, key=lambda name: len(references[name]))
    reference = references[reference_name]
    eligible = [name for name, sequence in records.items() if len(sequence) >= 0.5 * len(reference)]
    selected = eligible[0] if len(eligible) == 1 else None
    flank = min(500, max(1, len(reference) // 4))
    anchor_name = reference_name + '__origin_anchor'
    write_fasta('orientation_reference.fasta', {reference_name: reference,
        anchor_name: reference[-flank:] + reference[:flank]})
    write_fasta('orientation_target.fasta', {selected: records[selected] * 2} if selected else {})
    Path('orientation_input.json').write_text(json.dumps(dict(sample=args.sample, reference=reference_name,
        chromosome=selected, eligible_chromosomes=eligible, origin_anchor=anchor_name,
        origin_anchor_position=flank), indent=2) + '\n')


def alignment(fields, reference, sequence, max_gap, query_origin=0):
    qlen, qstart, qend, tlen, start, end = map(int, (fields[1], fields[2], fields[3], fields[6], fields[7], fields[8]))
    strand = fields[4]
    target = sequence * 2
    if qlen != len(reference) or tlen != len(target) or not (0 <= qstart < qend <= qlen and 0 <= start < end <= tlen):
        raise ValueError('Orientation PAF/FASTA coordinates disagree')
    query = reference[qstart:qend]
    if strand == '-':
        query = query.translate(COMP)[::-1]
    elif strand != '+':
        raise ValueError('Invalid orientation strand')
    cs = next((tag[5:] for tag in fields[12:] if tag.startswith('cs:Z:')), '')
    tokens = CS.findall(cs)
    if not tokens or ''.join(tokens) != cs:
        raise ValueError('Orientation PAF requires complete cs tags')
    qi, ti, nearest, origin_deleted, known_matches, known_total = 0, start, None, False, 0, 0
    for token in tokens:
        op, value = token[0], token[1:].upper()
        if op in ':=*':
            size = 1 if op == '*' else int(value) if op == ':' else len(value)
            tpart, qpart = target[ti:ti + size], query[qi:qi + size]
            if (op in ':=' and (tpart != qpart or (op == '=' and tpart != value))) or (
                    op == '*' and (tpart != value[0] or qpart != value[1])):
                raise ValueError('Orientation alignment bases disagree with FASTA')
            # Only the first reference positions are needed to anchor the cut.
            for offset in range(size):
                qpos = qstart + qi + offset if strand == '+' else qend - 1 - qi - offset
                left, right = tpart[offset], qpart[offset]
                if left in 'ACGT' and right in 'ACGT':
                    known_total += 1
                    known_matches += left == right
                delta = qpos - query_origin
                if 0 <= delta <= max_gap and (nearest is None or delta < nearest[0]):
                    nearest = (delta, (ti + offset) % len(sequence))
            qi += size
            ti += size
        elif op == '+':
            if query[qi:qi + len(value)] != value:
                raise ValueError('Orientation insertion disagrees with FASTA')
            low = qstart + qi if strand == '+' else qend - qi - len(value)
            if low <= query_origin < low + len(value):
                origin_deleted = True
            known_total += sum(base in 'ACGT' for base in value)
            qi += len(value)
        elif op == '-':
            if target[ti:ti + len(value)] != value:
                raise ValueError('Orientation deletion disagrees with FASTA')
            ti += len(value)
            known_total += sum(base in 'ACGT' for base in value)
    if qi != len(query) or ti != end:
        raise ValueError('Orientation cs span disagrees with PAF coordinates')
    if nearest is None:
        return None
    qpos, position = nearest
    if qpos == 0:
        return dict(position=position, reference_position=0,
                    known_identity=known_matches / max(1, known_total),
                    status='REFERENCE_ORIGIN_MASKED' if sequence[position] == 'N' else 'REFERENCE_ORIENTED')
    step = 1 if strand == '+' else -1
    predicted = (position - step * qpos) % len(sequence)
    if all(sequence[(predicted + step * offset) % len(sequence)] == 'N' for offset in range(qpos)):
        return dict(position=predicted, reference_position=0, status='REFERENCE_ORIGIN_MASKED',
                    known_identity=known_matches / max(1, known_total))
    if origin_deleted:
        return dict(position=position, reference_position=qpos, status='REFERENCE_ORIGIN_DELETED',
                    known_identity=known_matches / max(1, known_total))
    return None


def orient(args):
    records, references = fasta(args.consensus), fasta(args.reference)
    info = json.loads(Path(args.info).read_text())
    if info['sample'] != args.sample:
        raise ValueError('Orientation metadata sample mismatch')
    reference = references[info['reference']]
    chrom = info['chromosome']
    metadata = dict(sample=args.sample, orientation_reference=info['reference'],
        orientation_status='NO_ELIGIBLE_CHROMOSOME' if not info['eligible_chromosomes'] else 'MULTIPLE_CHROMOSOMES',
        orientation_input_strand='', orientation_rotation=0, orientation_reference_start=None,
        orientation_changed=False, orientation_alignment_fraction=0,
        interpretation='Coordinate normalization preserves DNA/masking and does not establish circular completeness')
    if chrom:
        sequence = records[chrom]
        supported = {'+': bytearray(len(reference)), '-': bytearray(len(reference))}
        anchors = {'+': [], '-': []}
        for line in Path(args.paf).read_text().splitlines():
            fields = line.split('\t')
            if len(fields) < 12:
                raise ValueError('Malformed orientation PAF')
            if fields[0] not in [info['reference'], info.get('origin_anchor')] or fields[5] != chrom:
                raise ValueError('Unexpected orientation PAF sequence ID')
            qstart, qend = int(fields[2]), int(fields[3])
            strand = fields[4]
            if fields[0] == info.get('origin_anchor'):
                position = info['origin_anchor_position']
                if qstart > position - 20 or qend < position + 20:
                    continue
                anchor = alignment(fields, references[fields[0]], sequence, args.max_origin_gap, query_origin=position)
                if anchor and anchor['known_identity'] >= args.min_identity:
                    anchors[strand].append(anchor)
                continue
            if qend - qstart < args.min_alignment or int(fields[9]) / max(1, int(fields[10])) < args.min_identity:
                continue
            anchor = alignment(fields, reference, sequence, args.max_origin_gap)
            supported[strand][qstart:qend] = b'\x01' * (qend - qstart)
            if anchor:
                anchors[strand].append(anchor)
        scores = {strand: sum(bits) for strand, bits in supported.items()}
        best = max(scores, key=scores.get)
        score = scores[best]
        metadata.update(orientation_status='NO_CONFIDENT_ALIGNMENT',
                        orientation_alignment_fraction=score / len(reference))
        if score / len(reference) >= args.min_fraction and score / max(1, sum(scores.values())) >= 0.9:
            metadata['orientation_input_strand'] = best
            transformed = sequence if best == '+' else sequence.translate(COMP)[::-1]
            positions = {anchor['position'] for anchor in anchors[best]}
            if len(positions) == 1:
                priority = {'REFERENCE_ORIENTED': 0, 'REFERENCE_ORIGIN_MASKED': 1, 'REFERENCE_ORIGIN_DELETED': 2}
                anchor = min(anchors[best], key=lambda value: priority[value['status']])
                position = anchor['position']
                rotation = position if best == '+' else len(sequence) - 1 - position
                transformed = transformed[rotation:] + transformed[:rotation]
                metadata.update(orientation_status=anchor['status'], orientation_rotation=rotation,
                    orientation_reference_start=anchor['reference_position'] + 1)
            else:
                metadata['orientation_status'] = 'STRAND_ONLY_ORIGIN_UNRESOLVED'
            records[chrom] = transformed
            metadata['orientation_changed'] = transformed != sequence
            if len(transformed) != len(sequence) or transformed.count('N') != sequence.count('N'):
                raise ValueError('Orientation altered sequence length or masking')
            metadata.update(orientation_input_sha256=hashlib.sha256(sequence.encode()).hexdigest(),
                orientation_output_sha256=hashlib.sha256(transformed.encode()).hexdigest())
        elif score / len(reference) >= args.min_fraction:
            metadata['orientation_status'] = 'AMBIGUOUS_STRAND'
    write_fasta(f'{args.sample}.consensus.fa', records)
    Path(f'{args.sample}.orientation.json').write_text(json.dumps(metadata, indent=2) + '\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    prepare_parser = sub.add_parser('prepare')
    orient_parser = sub.add_parser('orient')
    for command in [prepare_parser, orient_parser]:
        for name in ['sample', 'consensus', 'reference']:
            command.add_argument('--' + name, required=True)
    for name in ['paf', 'info']:
        orient_parser.add_argument('--' + name, required=True)
    orient_parser.add_argument('--min-fraction', type=float, default=0.8)
    orient_parser.add_argument('--min-identity', type=float, default=0.95)
    orient_parser.add_argument('--max-origin-gap', type=int, default=1000)
    orient_parser.add_argument('--min-alignment', type=int, default=500)
    args = parser.parse_args()
    if args.command == 'orient' and (not 0 < args.min_fraction <= 1 or not 0 < args.min_identity <= 1 or args.max_origin_gap < 0 or args.min_alignment < 1):
        parser.error('Invalid orientation thresholds')
    {'prepare': prepare, 'orient': orient}[args.command](args)


if __name__ == '__main__':
    main()
