#!/usr/bin/env python3
"""Merge two plasmid linearizations without summing duplicate read evidence."""
import argparse
import csv
import gzip
import json
from pathlib import Path
import re

from plasmids import fasta_records

COMP = str.maketrans('ACGTN', 'TGCAN')
CIGAR = re.compile(r'(\d+)([MIDNSHP=X])')
CS = re.compile(r':\d+|=[A-Za-z]+|\*[A-Za-z]{2}|\+[A-Za-z]+|-[A-Za-z]+')


def authority(position, length):
    return 0 if length // 4 <= position < 3 * length // 4 else 1


def depth_values(path, contig, length):
    values = [None] * length
    for line in Path(path).read_text().splitlines():
        name, position, depth = line.split('\t')
        if name != contig:
            continue
        position, depth = int(position) - 1, int(depth)
        if not 0 <= position < length or values[position] is not None or depth < 0:
            raise ValueError('Invalid or duplicate depth coordinate')
        values[position] = depth
    if None in values:
        raise ValueError('Depth must include every plasmid position')
    return values


def mask_values(path, contig, length):
    values = bytearray(length)
    for line in Path(path).read_text().splitlines():
        if not line.strip():
            continue
        name, start, end = line.split('\t')[:3]
        if name != contig:
            continue
        start, end = int(start), int(end)
        if not 0 <= start < end <= length:
            raise ValueError('Invalid mask interval')
        values[start:end] = b'\x01' * (end - start)
    return values


def variants(path, contig, reference, sample):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as handle:
        for line in handle:
            if line.startswith('#CHROM'):
                header = line.rstrip().split('\t')
                if header[9:] != [sample]:
                    raise ValueError('VCF sample differs from plasmid sample')
            if line.startswith('#'):
                continue
            fields = line.rstrip().split('\t')
            if fields[0] != contig:
                continue
            start, ref, alt = int(fields[1]) - 1, fields[3].upper(), fields[4].upper()
            if reference[start:start + len(ref)] != ref or not ref or not alt or set(ref + alt) - set('ACGT'):
                raise ValueError('Expected reference-matching, nonsymbolic biallelic VCF')
            yield start, ref, alt


def merge_consensus(reference, selection, depths, masks, vcfs, sample, min_depth):
    length, rotation = len(reference), selection['rotation']
    rotations = [0, rotation]
    merged_depth = [depths[authority(i, length)][(i - rotations[authority(i, length)]) % length]
                    for i in range(length)]
    masked = bytearray(masks[authority(i, length)][(i - rotations[authority(i, length)]) % length]
                       or merged_depth[i] < min_depth or reference[i] == 'N' for i in range(length))
    units = [base if not masked[i] else 'N' for i, base in enumerate(reference)]
    events, reasons = [], {}
    for source, path in enumerate(vcfs):
        rotated = reference[rotations[source]:] + reference[:rotations[source]]
        for start, ref, alt in variants(path, selection['contig'], rotated, sample):
            positions = [(start + rotations[source] + j) % length for j in range(len(ref))]
            if authority(positions[0], length) != source:
                continue
            if any(authority(i, length) != source for i in positions):
                # Do not combine parts of an indel from independently called coordinate systems.
                for i in positions:
                    masked[i] = 1
                reasons['indel_crosses_evidence_seam'] = reasons.get('indel_crosses_evidence_seam', 0) + 1
                continue
            if any(masked[i] for i in positions):
                continue
            events.append((positions, ref, alt))
    occupied, conflicts = set(), set()
    for positions, ref, alt in events:
        overlap = occupied.intersection(positions)
        if overlap:
            conflicts.update(positions)
            for previous, _, _ in events:
                if overlap.intersection(previous):
                    conflicts.update(previous)
        occupied.update(positions)
    for positions, ref, alt in events:
        if conflicts.intersection(positions):
            for i in positions:
                masked[i] = 1
            reasons['overlapping_variants'] = reasons.get('overlapping_variants', 0) + 1
            continue
        prefix = 0
        while prefix < min(len(ref), len(alt)) and ref[prefix] == alt[prefix]:
            prefix += 1
        suffix = 0
        while suffix < min(len(ref) - prefix, len(alt) - prefix) and ref[-1 - suffix] == alt[-1 - suffix]:
            suffix += 1
        old = ref[prefix:len(ref) - suffix if suffix else len(ref)]
        new = alt[prefix:len(alt) - suffix if suffix else len(alt)]
        changed = positions[prefix:len(ref) - suffix if suffix else len(ref)]
        if len(old) == len(new):
            for i, base in zip(changed, new):
                units[i] = base
        elif not new:
            for i in changed:
                units[i] = ''
        elif not old:
            anchor = positions[prefix - 1] if prefix else (positions[0] - 1) % length
            if masked[anchor]:
                continue
            units[anchor] += new
        else:
            for i in positions:
                masked[i] = 1
            reasons['complex_variant_masked'] = reasons.get('complex_variant_masked', 0) + 1
    for i in range(length):
        if masked[i]:
            units[i] = 'N'
    return units, merged_depth, masked, reasons


def mapped_evidence(paths, contig, length, rotation, min_mapq, keep_duplicates):
    # Merge both views by read name before coordinate deduplication. A mate can
    # be absent in one view near its artificial boundary; it must not turn a
    # single fragment into two differently sized fragment keys.
    names = {}
    for source, path in enumerate(paths):
        offset = rotation if source else 0
        with Path(path).open() as handle:
            for line in handle:
                if line.startswith('@'):
                    continue
                fields = line.rstrip().split('\t')
                name, flag = fields[0], int(fields[1])
                if flag & 0xF04 or fields[2] != contig or int(fields[4]) < min_mapq:
                    continue
                tokens = CIGAR.findall(fields[5])
                if ''.join(n + op for n, op in tokens) != fields[5]:
                    raise ValueError('Invalid read CIGAR')
                start, position = int(fields[3]) - 1, int(fields[3]) - 1
                aligned = []
                for count, operation in tokens:
                    count = int(count)
                    if operation in 'M=X':
                        aligned.extend(range(position, position + count))
                    if operation in 'MDN=X':
                        position += count
                if start < 0 or position > length:
                    raise ValueError('Read extends outside its linear reference')
                canonical = [(i + offset) % length for i in aligned]
                usable = any(authority(i, length) == source for i in canonical)
                junction = any(a > b for a, b in zip(canonical, canonical[1:]))
                mate = 1 if flag & 64 else 2 if flag & 128 else 0
                geometry = ((start + offset) % length, (position + offset) % length, bool(flag & 16))
                options = names.setdefault(name, {}).setdefault(mate, {})
                old_usable, old_junction = options.get(geometry, (False, False))
                options[geometry] = (usable or old_usable, junction or old_junction)
    reads, fragments, junction_reads, junction_fragments = set(), set(), set(), set()
    for name, mates in names.items():
        reliable = {}
        for mate, options in mates.items():
            usable = {geometry: flags for geometry, flags in options.items() if flags[0]}
            if len(usable) == 1:
                reliable[mate] = next(iter(usable.items()))
            elif not usable and len(options) == 1:
                reliable[mate] = next(iter(options.items()))
        geometry = tuple(sorted((mate, *item[0]) for mate, item in reliable.items()))
        fragment = name if keep_duplicates else geometry
        for mate, (coordinates, (usable, junction)) in reliable.items():
            if not usable:
                continue
            read = (fragment, mate)
            reads.add(read)
            fragments.add(fragment)
            if junction:
                junction_reads.add(read)
                junction_fragments.add(fragment)
    return dict(mapped_reads=len(reads), mapped_fragments=len(fragments),
                circular_junction_reads=len(junction_reads), circular_junction_fragments=len(junction_fragments))


def candidate_units(panel, paf, reference, contig):
    length = len(reference)
    result = {name: [None] * length for name in panel}
    for line in Path(paf).read_text().splitlines():
        fields = line.split('\t')
        if len(fields) < 12 or fields[0] not in panel or fields[5] != contig:
            raise ValueError('Unexpected candidate PAF record')
        if int(fields[1]) != len(panel[fields[0]]) or int(fields[6]) != 2 * length:
            raise ValueError('Candidate PAF/FASTA lengths disagree')
        if int(fields[9]) / max(1, int(fields[10])) < 0.95:
            continue
        query = panel[fields[0]][int(fields[2]):int(fields[3])]
        if fields[4] == '-':
            query = query.translate(COMP)[::-1]
        elif fields[4] != '+':
            raise ValueError('Invalid candidate strand')
        ti, qi = int(fields[7]), 0
        cs = next((tag[5:] for tag in fields[12:] if tag.startswith('cs:Z:')), '')
        tokens = CS.findall(cs)
        if not tokens or ''.join(tokens) != cs:
            raise ValueError('Candidate alignment requires complete cs tags')
        units = result[fields[0]]
        for token in tokens:
            op, value = token[0], token[1:].upper()
            size = int(value) if op == ':' else 1 if op == '*' else len(value)
            if op in ':=*':
                qpart = query[qi:qi + size]
                tpart = (reference * 2)[ti:ti + size]
                if (op in ':=' and qpart != tpart) or (op == '=' and qpart != value) or (op == '*' and tpart + qpart != value):
                    raise ValueError('Candidate alignment bases disagree')
                for j, base in enumerate(qpart):
                    position = (ti + j) % length
                    if units[position] is not None and units[position] != base:
                        raise ValueError('Conflicting candidate placements')
                    units[position] = base
                qi += size
                ti += size
            elif op == '+':
                if query[qi:qi + size] != value:
                    raise ValueError('Candidate insertion disagrees')
                anchor = (ti - 1) % length
                if units[anchor] is not None:
                    units[anchor] += value
                qi += size
            elif op == '-':
                if (reference * 2)[ti:ti + size] != value:
                    raise ValueError('Candidate deletion disagrees')
                for j in range(size):
                    units[(ti + j) % length] = ''
                ti += size
        if qi != len(query) or ti != int(fields[8]):
            raise ValueError('Candidate alignment spans disagree')
    return result


def identify(reference, observed, candidates, min_sites, detected, mapped):
    length = len(reference)
    # Indel placement in repeats can differ between minimap2 and VCF normalization.
    # Exclude indels and their neighborhood from SNP-based panel discrimination.
    excluded = set()
    for units in [observed, *candidates.values()]:
        for i, value in enumerate(units):
            if value is not None and len(value) != 1:
                excluded.update((i + j) % length for j in range(-20, 21))
    assessed = [i for i, base in enumerate(observed) if base in 'ACGT' and len(base) == 1 and i not in excluded]
    diagnostic = [i for i in assessed if len({units[i] for units in candidates.values() if units[i] in ['A', 'C', 'G', 'T']}) > 1]
    rows, compatible = [], []
    for name, units in candidates.items():
        covered = [i for i in assessed if units[i] in ['A', 'C', 'G', 'T']]
        mismatches = [i for i in covered if units[i] != observed[i]]
        fraction = len(covered) / len(assessed) if assessed else 0
        excluded_candidate = fraction >= 0.95 and len(mismatches) >= min_sites
        if not excluded_candidate:
            compatible.append(name)
        rows.append(dict(reference=name, assessed_positions=len(covered), assessed_fraction=fraction,
            conflicting_positions=len(mismatches), conflicting_reference_positions=[i + 1 for i in mismatches],
            excluded=excluded_candidate))
    if not mapped:
        status, compatible = 'NO_EVIDENCE', []
    elif not detected:
        status = 'INSUFFICIENT_PLASMID_EVIDENCE'
    elif not assessed:
        status = 'INSUFFICIENT_DIAGNOSTIC_COVERAGE'
    elif not compatible:
        status = 'NO_COMPATIBLE_PANEL_REFERENCE'
    elif len(compatible) > 1:
        status = 'AMBIGUOUS_WITHIN_PANEL'
    else:
        row = next(row for row in rows if row['reference'] == compatible[0])
        status = 'DISTINGUISHED_AT_ASSESSED_SITES' if row['conflicting_positions'] == 0 and row['assessed_fraction'] >= 0.95 else 'CLOSEST_PANEL_REFERENCE'
    return dict(identification_status=status, compatible_candidates=compatible,
                diagnostic_positions_callable=len(diagnostic), minimum_conflicting_sites=min_sites,
                assessed_positions=len(assessed), candidates=rows,
                interpretation='Compatibility is evaluated at callable aligned SNP positions. Indels and 20 bp flanks are excluded; unassessed sequence and novel plasmid variants remain unresolved. Panel matching does not identify the chromosome strain or prove an intact circular plasmid.')


def run(args):
    selection = json.loads(Path(args.selection).read_text())
    if selection['sample'] != args.sample:
        raise ValueError('Plasmid selection sample mismatch')
    contig, length = selection['contig'], selection['length']
    reference = fasta_records(args.reference)[contig]
    if len(reference) != length or selection['rotation'] != length // 2:
        raise ValueError('Plasmid reference/rotation metadata mismatch')
    depths = [depth_values(path, contig, length) for path in [args.linear_depth, args.rotated_depth]]
    masks = [mask_values(path, contig, length) for path in [args.linear_mask, args.rotated_mask]]
    units, depth, mask, reasons = merge_consensus(reference, selection, depths, masks,
        [args.linear_vcf, args.rotated_vcf], args.sample, args.min_depth)
    sequence = ''.join(units)
    if not sequence:
        raise ValueError('No retained plasmid sequence')
    evidence = mapped_evidence([args.linear_sam, args.rotated_sam], contig, length,
        selection['rotation'], args.min_mapq, args.keep_duplicates)
    breadth = sum(value > 0 for value in depth) / length
    detected = evidence['mapped_reads'] >= args.min_reads and breadth >= args.min_breadth
    status = 'detected' if detected else 'insufficient_evidence' if evidence['mapped_reads'] else 'not_detected'
    candidates = candidate_units(fasta_records(args.panel), args.paf, reference, contig)
    identification = identify(reference, units, candidates, args.min_diagnostic_sites, detected, evidence['mapped_reads'])
    row = dict(sample=args.sample, detection=status, reference_candidate=selection['selected_reference'],
        tied_candidates=';'.join(selection['tied_candidates']), reference_length=length, **evidence,
        mean_depth=f'{sum(depth) / length:.6f}', breadth_1x=f'{breadth:.6f}',
        breadth_min_depth=f'{sum(value >= args.min_depth for value in depth) / length:.6f}',
        consensus_non_N_fraction=f'{(len(sequence) - sequence.count("N")) / len(sequence):.6f}',
        identification_status=identification['identification_status'],
        compatible_candidates=';'.join(identification['compatible_candidates']),
        diagnostic_positions_callable=identification['diagnostic_positions_callable'], circular_mapping='two_linearizations')
    with Path(f'{args.sample}.plasmid.tsv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(row), delimiter='\t')
        writer.writeheader()
        writer.writerow(row)
    Path(f'{args.sample}.plasmid.consensus.fa').write_text(
        f'>{contig} sample={args.sample} detection={status} reference_candidate={selection["selected_reference"]}\n' +
        '\n'.join(sequence[i:i + 80] for i in range(0, len(sequence), 80)) + '\n')
    identification.update(sample=args.sample, selected_reference=selection['selected_reference'],
        circular_rotation=selection['rotation'], evidence_method='original middle half; rotated outer halves; depths are selected, never summed',
        consensus_masked_reasons=reasons, **evidence)
    Path(f'{args.sample}.plasmid.identification.json').write_text(json.dumps(identification, indent=2) + '\n')
    Path(f'{args.sample}.plasmid.circular_depth.tsv').write_text(''.join(f'{contig}\t{i + 1}\t{value}\n' for i, value in enumerate(depth)))
    with Path(f'{args.sample}.plasmid.circular_mask.bed').open('w') as handle:
        start = None
        for i, value in enumerate([*mask, 0]):
            if value and start is None:
                start = i
            elif not value and start is not None:
                handle.write(f'{contig}\t{start}\t{i}\n')
                start = None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ['sample', 'reference', 'selection', 'linear-vcf', 'rotated-vcf', 'linear-mask', 'rotated-mask',
                 'linear-depth', 'rotated-depth', 'linear-sam', 'rotated-sam', 'panel', 'paf']:
        parser.add_argument('--' + name, required=True)
    for name, default in [('min-depth', 5), ('min-mapq', 20), ('min-reads', 20), ('min-diagnostic-sites', 2)]:
        parser.add_argument('--' + name, type=int, default=default)
    parser.add_argument('--min-breadth', type=float, default=0.9)
    parser.add_argument('--keep-duplicates', action='store_true')
    args = parser.parse_args()
    if args.min_depth < 1 or args.min_reads < 1 or args.min_diagnostic_sites < 1 or args.min_mapq < 0 or not 0 < args.min_breadth <= 1:
        parser.error('Invalid thresholds')
    run(args)


if __name__ == '__main__':
    main()
