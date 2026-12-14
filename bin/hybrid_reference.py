#!/usr/bin/env python3
"""Select a Ct chromosome and graft unambiguous base-aligned contig sequence onto it."""
import argparse
import base64
from collections import Counter
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import re


def sha(sequence):
    return hashlib.sha256(sequence.encode()).hexdigest()


def read_fasta(path):
    path = Path(path)
    opener = gzip.open if path.suffix == '.gz' else open
    records, name = {}, None
    with opener(path, 'rt') as handle:
        for line in handle:
            if line.startswith('>'):
                name = line[1:].split()[0]
                if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', name) or name in records:
                    raise ValueError('Invalid or duplicate FASTA ID: ' + name)
                records[name] = []
            elif line.strip():
                if name is None:
                    raise ValueError('Sequence before FASTA header')
                records[name].append(line.strip().upper())
    result = {name: ''.join(parts) for name, parts in records.items()}
    if any(not seq or set(seq) - set('ACGTRYSWKMBDHVN') for seq in result.values()):
        raise ValueError('FASTA must contain nonempty IUPAC DNA sequences')
    return result


def write_fasta(path, records):
    with Path(path).open('w') as handle:
        for name, sequence in records.items():
            handle.write('>' + name + '\n')
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start:start + 80] + '\n')


def normalize(sequence):
    return ''.join(base if base in 'ACGT' else 'N' for base in sequence)


def read_denovo_status(path, sample):
    if not path:
        return None
    with Path(path).open() as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    if len(rows) != 1 or rows[0]['sample'] != sample:
        raise ValueError('Assembler status sample does not match task sample')
    status = rows[0]
    expected = {'ASSEMBLED': ('NONE', '0'),
                'REFERENCE_ONLY_ASSEMBLY_FAILED': ('INVALID_KMER_COVERAGE_HISTOGRAM', '64'),
                'REFERENCE_ONLY_NO_CONTIGS': ('NO_CONTIGS', '0')}
    if expected.get(status['denovo_status']) != (status['denovo_reason'], status['denovo_exit_code']):
        raise ValueError('Unexpected assembler fallback status')
    return status


def finalize_assembly_contigs(contigs, output, status_path='', sample=''):
    status = read_denovo_status(status_path, sample)
    records = read_fasta(contigs)
    fallback = status and status['denovo_status'].startswith('REFERENCE_ONLY_')
    if not records and not fallback:
        raise ValueError('Assembler emitted an empty contig FASTA')
    if records and fallback:
        raise ValueError('Failed assembler output must not be used as contig evidence')
    write_fasta(output, records)


def apply_denovo_status(metadata_path, status_path, sample, output):
    metadata = json.loads(Path(metadata_path).read_text())
    if metadata['sample'] != sample:
        raise ValueError('Assembly metadata sample does not match task sample')
    status = read_denovo_status(status_path, sample)
    if status:
        fallback = status['denovo_status'].startswith('REFERENCE_ONLY_')
        if fallback and (metadata['denovo_contigs'] or metadata['hybrid_contig_bases']):
            raise ValueError('Failed assembly contributed contig sequence')
        if not fallback and not metadata['denovo_contigs']:
            raise ValueError('Successful assembler status has no contigs')
        metadata.update({key: status[key] for key in ['denovo_status', 'denovo_reason', 'denovo_exit_code']})
        if metadata['denovo_reason'] == 'NONE':
            metadata['denovo_reason'] = ''
    elif metadata['denovo_status'] == 'NO_TARGET_READS':
        metadata['denovo_reason'] = 'NO_TARGET_READS'
    Path(output).write_text(json.dumps(metadata, indent=2) + '\n')


def prepare_panel(args):
    records = read_fasta(args.panel)
    if not records:
        raise ValueError('Empty chromosome panel')
    write_fasta('chromosomes.fasta', {name: normalize(seq) for name, seq in records.items()})


def select(args):
    panel = read_fasta(args.panel)
    fallback = read_fasta(args.fallback)
    distances = []
    seen = set()
    for line in Path(args.distances).read_text().splitlines():
        reference, query, distance, pvalue, hashes = line.split('\t')
        if reference not in panel:
            raise ValueError('Mash reference ID missing from panel: ' + reference)
        if reference in seen:
            raise ValueError('Duplicate Mash reference ID: ' + reference)
        seen.add(reference)
        shared, total = map(int, hashes.split('/'))
        distance, pvalue = float(distance), float(pvalue)
        if not all(math.isfinite(value) and 0 <= value <= 1 for value in [distance, pvalue]) or not 0 <= shared <= total or total < 1:
            raise ValueError('Invalid Mash evidence for ' + reference)
        distances.append(dict(reference=reference, distance=distance, pvalue=pvalue,
                              shared_hashes=shared, total_hashes=total))
    distances.sort(key=lambda r: (r['distance'], -r['shared_hashes'], r['reference']))
    eligible = [r for r in distances if r['distance'] <= args.max_distance and
                r['pvalue'] <= args.max_pvalue and r['shared_hashes'] >= args.min_hashes]
    best = eligible[0] if eligible else None
    raw_best = distances[0] if distances else None
    rejection_reasons = []
    if not best:
        if raw_best is None:
            rejection_reasons.append('NO_READ_KMER_MATCHES')
        else:
            if raw_best['distance'] > args.max_distance:
                rejection_reasons.append('MASH_DISTANCE_ABOVE_LIMIT')
            if raw_best['pvalue'] > args.max_pvalue:
                rejection_reasons.append('MASH_PVALUE_ABOVE_LIMIT')
            if raw_best['shared_hashes'] < args.min_hashes:
                rejection_reasons.append('INSUFFICIENT_SHARED_HASHES')
    records = {best['reference']: panel[best['reference']]} if best else fallback
    if not records:
        raise ValueError('Empty fallback reference')
    write_fasta('selected.fasta', records)
    metadata = dict(sample=args.sample, assembly_method='hybrid',
        assembly_reference=';'.join(records),
        selection_status='SELECTED' if best else 'FALLBACK_INSUFFICIENT_KMER_EVIDENCE',
        selection_mash_distance=best['distance'] if best else None,
        selection_shared_hashes=best['shared_hashes'] if best else 0,
        selection_query_source=getattr(args, 'query_source', 'unknown'),
        selection_best_candidate=raw_best['reference'] if raw_best else '',
        selection_best_distance=raw_best['distance'] if raw_best else None,
        selection_best_pvalue=raw_best['pvalue'] if raw_best else None,
        selection_best_shared_hashes=raw_best['shared_hashes'] if raw_best else 0,
        selection_rejection_reasons=';'.join(rejection_reasons),
        selection_ties=[r['reference'] for r in eligible if best and
                        r['distance'] == best['distance'] and r['shared_hashes'] == best['shared_hashes']],
        selection_thresholds=dict(max_distance=args.max_distance, max_pvalue=args.max_pvalue,
                                  min_shared_hashes=args.min_hashes),
        selected_sequence_sha256={name: sha(seq) for name, seq in records.items()})
    Path(f'{args.sample}.selection.json').write_text(json.dumps(metadata, indent=2) + '\n')


CS = re.compile(r'(:\d+|=[A-Za-z]+|\*[A-Za-z]{2}|\+[A-Za-z]+|-[A-Za-z]+)')
COMPLEMENT = str.maketrans('ACGTRYSWKMBDHVN', 'TGCAYRSWMKVHDBN')


def alignment(fields, references, contigs, max_indel):
    """Return reference-position alleles, insertions and deletions; validate cs against DNA."""
    qname, qlen, qstart, qend, strand, tname, tlen, tstart, tend = fields[:9]
    qlen, qstart, qend, tlen, tstart, tend = map(int, (qlen, qstart, qend, tlen, tstart, tend))
    target, query = references[tname], contigs[qname]
    if qlen != len(query) or tlen != len(target) or not (0 <= qstart < qend <= qlen and 0 <= tstart < tend <= tlen):
        raise ValueError('PAF coordinates do not match FASTA lengths')
    query = query[qstart:qend]
    if strand == '-':
        query = query.translate(COMPLEMENT)[::-1]
    elif strand != '+':
        raise ValueError('Invalid PAF strand')
    tags = {tag.split(':', 2)[0]: tag.split(':', 2)[2] for tag in fields[12:]}
    cs = tags.get('cs', '')
    tokens = CS.findall(cs)
    if not tokens or ''.join(tokens) != cs:
        raise ValueError('PAF requires complete base-level cs tags (minimap2 -c --cs=long)')
    if any(len(token) - 1 > max_indel for token in tokens if token[0] in '+-'):
        return None
    # Terminal indels lack flanking alignment support and are not grafted.
    if tokens[0][0] in '+-' or tokens[-1][0] in '+-':
        return None
    qi, ti = 0, tstart
    bases, insertions, deletions = [], {}, []
    for token in tokens:
        op, value = token[0], token[1:].upper()
        if op in ':=':
            size = int(value) if op == ':' else len(value)
            refpart, querypart = target[ti:ti + size], query[qi:qi + size]
            if refpart != querypart or (op == '=' and refpart != value):
                raise ValueError('PAF match disagrees with FASTA')
            bases.extend((ti + offset, base) for offset, base in enumerate(querypart))
            ti += size
            qi += size
        elif op == '*':
            if target[ti:ti + 1] != value[0] or query[qi:qi + 1] != value[1]:
                raise ValueError('PAF substitution disagrees with FASTA')
            bases.append((ti, value[1]))
            ti += 1
            qi += 1
        elif op == '+':
            if query[qi:qi + len(value)] != value:
                raise ValueError('PAF insertion disagrees with FASTA')
            insertions[ti] = value
            qi += len(value)
        elif op == '-':
            if target[ti:ti + len(value)] != value:
                raise ValueError('PAF deletion disagrees with FASTA')
            deletions.append((ti, ti + len(value)))
            bases.extend((position, '') for position in range(ti, ti + len(value)))
            ti += len(value)
    if qi != len(query) or ti != tend:
        raise ValueError('PAF cs span disagrees with coordinates')
    return dict(query=qname, target=tname, start=tstart, end=tend,
                bases=bases, insertions=insertions, deletions=deletions)


def validated_bridge(fields, references, contigs):
    """Check read-validation provenance and bind it to this exact DNA and alignment."""
    tag = next((tag[5:] for tag in fields[12:] if tag.startswith('rv:Z:')), None)
    if tag is None:
        return False
    evidence = json.loads(base64.urlsafe_b64decode(tag).decode())
    plain = '\t'.join(f for f in fields if not f.startswith('rv:Z:'))
    if evidence.get('schema') != 'ct-read-validated-bridge-v1' or evidence.get('paf_sha256') != sha(plain) or evidence.get('contig_sha256') != sha(contigs[fields[0]]) or evidence.get('reference_sha256') != sha(references[fields[5]]):
        raise ValueError('Read-validated bridge provenance does not match alignment/FASTA')
    v = evidence['validation']
    if not (v.get('accepted') is True and v.get('deduplicated') is True and v.get('indels_supported') is True and v.get('body_bases',0) >= 100 and .95 <= v.get('body_supported_fraction',0) <= 1 and v.get('diagnostic_sites',0) >= 2 and .9 <= v.get('diagnostic_supported_fraction',0) <= 1 and v.get('left_boundary_links',0) >= 5 and v.get('right_boundary_links',0) >= 5 and v.get('min_depth',0) >= 5 and v.get('min_base_quality',0) >= 20 and v.get('diagnostic_min_mapq',0) >= 20 and v.get('min_allele_fraction',0) >= .8):
        raise ValueError('Read-validated bridge lacks required evidence')
    if v['body_bases'] != int(fields[3])-int(fields[2])-1000 or v.get('read_source') not in ['host_filtered_trimmed','ct_extracted_benchmark']:
        raise ValueError('Bridge validation span or read source is invalid')
    cs = next((tag[5:] for tag in fields[12:] if tag.startswith('cs:Z:')), '')
    if any(len(t)-1 > 20 for t in CS.findall(cs) if t[0] in '+-'):
        raise ValueError('Bridge indel exceeds read-validation limit')
    left, right = evidence['left_anchor'], evidence['right_anchor']
    for anchor in [left,right]:
        if anchor['target'] != fields[5] or anchor['strand'] != fields[4] or anchor['qend']-anchor['qstart'] != 500 or anchor['mapq'] < 20 or not .95 <= anchor['identity'] <= 1:
            raise ValueError('Invalid read-validated bridge anchor')
    rstart, rend = (left['tstart'],right['tend']) if fields[4] == '+' else (right['tstart'],left['tend'])
    if (int(fields[2]),int(fields[3]),int(fields[7]),int(fields[8])) != (left['qstart'],right['qend'],rstart,rend):
        raise ValueError('Bridge alignment does not span validated anchors')
    return evidence


def hybrid(args):
    references = {name: normalize(seq) for name, seq in read_fasta(args.reference).items()}
    contigs = read_fasta(args.contigs)
    accepted, reasons, rescues = [], Counter(), []
    for line in Path(args.paf).read_text().splitlines():
        fields = line.split('\t')
        if len(fields) < 12:
            raise ValueError('Malformed PAF')
        if fields[5] not in references or fields[0] not in contigs:
            raise ValueError('PAF names are absent from FASTA')
        tags = {tag.split(':', 2)[0]: tag.split(':', 2)[2] for tag in fields[12:]}
        rescue = validated_bridge(fields, references, contigs)
        if tags.get('tp') == 'S':
            reasons['secondary'] += 1
        elif int(fields[11]) < args.min_mapq:
            reasons['low_mapq'] += 1
        elif int(fields[10]) < args.min_alignment:
            reasons['short_alignment'] += 1
        elif int(fields[9]) / max(1, int(fields[10])) < args.min_identity and not rescue:
            reasons['low_identity'] += 1
        else:
            record = alignment(fields, references, contigs, args.max_indel)
            if record is None:
                reasons['large_or_unanchored_indel'] += 1
            else:
                accepted.append(record)
                if rescue:
                    rescues.append(rescue)
    output, segments = {}, []
    copied, conflicts, inserted, deleted, insertion_conflicts = 0, 0, 0, 0, 0
    for index, (name, reference) in enumerate(references.items(), 1):
        bases = [None] * len(reference)
        ambiguous = bytearray(len(reference))
        maps = [record for record in accepted if record['target'] == name]
        inserts = {}
        for record in maps:
            for position, base in record['bases']:
                if base and base not in 'ACGT':
                    continue
                if bases[position] is None:
                    bases[position] = base
                elif bases[position] != base:
                    ambiguous[position] = 1
            for anchor, sequence in record['insertions'].items():
                inserts.setdefault(anchor, set()).add(sequence)
        # Absence of an insertion in another alignment spanning its anchor is disagreement.
        for anchor, alleles in inserts.items():
            for record in maps:
                if record['start'] < anchor < record['end']:
                    alleles.add(record['insertions'].get(anchor, ''))
        insertion_conflicts += sum(len(alleles) > 1 for alleles in inserts.values())
        # Reject entire conflicting deletion events, avoiding partially applied deletions.
        changed = True
        while changed:
            changed = False
            for record in maps:
                for start, end in record['deletions']:
                    if any(ambiguous[start:end]) and not all(ambiguous[start:end]):
                        ambiguous[start:end] = b'\x01' * (end - start)
                        changed = True
        result, hybrid_pos = [], 0
        current = None
        def segment(start, end, hstart, hend, source):
            nonlocal current
            if current and current[-1] == source and current[2] == start and current[4] == hstart:
                current[2], current[4] = end, hend
            else:
                current = [name, start, end, hstart, hend, source]
                segments.append(current)
        for position, reference_base in enumerate(reference):
            alleles = inserts.get(position, set())
            if len(alleles) == 1:
                sequence = next(iter(alleles))
                if sequence and not set(sequence) - set('ACGT') and not ambiguous[position] and not ambiguous[position - 1]:
                    result.append(sequence)
                    segment(position, position, hybrid_pos, hybrid_pos + len(sequence), 'contig_insertion')
                    hybrid_pos += len(sequence)
                    inserted += len(sequence)
            base = bases[position]
            if ambiguous[position]:
                base, source = reference_base, 'reference_conflict'
                conflicts += 1
            elif base is None:
                base, source = reference_base, 'reference_gap'
            else:
                source = 'contig_deletion' if base == '' else 'contig'
                copied += 1
                deleted += base == ''
            result.append(base)
            segment(position, position + 1, hybrid_pos, hybrid_pos + len(base), source)
            hybrid_pos += len(base)
        identifier = 'hybrid_' + args.sample + (f'_{index}' if len(references) > 1 else '')
        output[identifier] = ''.join(result)
    write_fasta(f'{args.sample}.hybrid.fasta', output)
    with Path(f'{args.sample}.hybrid_segments.tsv').open('w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerow(['selected_reference', 'reference_start_0based', 'reference_end', 'hybrid_start_0based', 'hybrid_end', 'source'])
        writer.writerows(segments)
    metadata = json.loads(Path(args.selection).read_text())
    metadata.update(denovo_assembler=getattr(args,'denovo_assembler','spades'), denovo_status='ASSEMBLED' if contigs else 'NO_TARGET_READS', denovo_contigs=len(contigs),
        denovo_length=sum(map(len, contigs.values())),
        hybrid_status='BUILT' if accepted else 'REFERENCE_ONLY_NO_ACCEPTED_ALIGNMENTS',
        hybrid_accepted_alignments=len(accepted), hybrid_read_validated_bridges=len(rescues),
        hybrid_bridge_evidence=rescues, hybrid_rejected_alignments=dict(reasons),
        hybrid_reference_length=sum(map(len, output.values())),
        hybrid_contig_bases=copied, hybrid_conflict_bases=conflicts,
        hybrid_inserted_bases=inserted, hybrid_deleted_bases=deleted,
        hybrid_reference_gap_bases=sum(map(len, references.values())) - copied - conflicts,
        hybrid_insertion_conflicts=insertion_conflicts,
        hybrid_sequence_sha256={name: sha(seq) for name, seq in output.items()},
        hybrid_thresholds=dict(min_mapq=args.min_mapq, min_identity=args.min_identity,
                               min_alignment=args.min_alignment, max_indel=args.max_indel))
    if getattr(args, 'alignment_preset', None):
        metadata['hybrid_alignment_preset'] = args.alignment_preset
    reference_length = sum(map(len, references.values()))
    fraction = copied / reference_length if reference_length else 0
    metadata['selection_contig_supported_fraction'] = fraction
    metadata['selection_assembly_support'] = ('BROAD_CONTIG_SUPPORT' if fraction >= 0.5 else
        'LIMITED_CONTIG_SUPPORT' if copied else 'NO_CONTIG_SUPPORT')
    Path(f'{args.sample}.hybrid.json').write_text(json.dumps(metadata, indent=2) + '\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    prepare = commands.add_parser('prepare-panel')
    prepare.add_argument('--panel', required=True)
    selection = commands.add_parser('select')
    for name in ['sample', 'panel', 'fallback', 'distances']:
        selection.add_argument('--' + name, required=True)
    selection.add_argument('--max-distance', type=float, default=0.1)
    selection.add_argument('--max-pvalue', type=float, default=1e-5)
    selection.add_argument('--min-hashes', type=int, default=100)
    selection.add_argument('--query-source', choices=['ct_extracted', 'host_filtered_trimmed', 'unknown'], default='unknown')
    build = commands.add_parser('hybrid')
    for name in ['sample', 'reference', 'contigs', 'paf', 'selection']:
        build.add_argument('--' + name, required=True)
    build.add_argument('--denovo-assembler',choices=['spades','unicycler'],default='spades')
    build.add_argument('--alignment-preset', choices=['asm5','asm10','asm20'], help='Preset used for the supplied contig PAF; omitted when unknown')
    build.add_argument('--min-mapq', type=int, default=20)
    build.add_argument('--min-identity', type=float, default=0.95)
    build.add_argument('--min-alignment', type=int, default=500)
    build.add_argument('--max-indel', type=int, default=10000)
    args = parser.parse_args()
    {'prepare-panel': prepare_panel, 'select': select, 'hybrid': hybrid}[args.command](args)


if __name__ == '__main__':
    main()
