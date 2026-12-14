#!/usr/bin/env python3
"""Compare polished benchmark genomes with a supplied genome (not a truth set)."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess

from benchmark_assembly_preprocessing import fasta, n50

COMP = str.maketrans('ACGTRYSWKMBDHVN', 'TGCAYRSWMKVHDBN')


def compare(label, path, reference, annotation, outdir, alignment_preset='asm5'):
    queries, targets = fasta(path), fasta(reference)
    called = {name: bytearray(len(seq)) for name, seq in targets.items()}
    differences = []
    paf = outdir / (label + '.polished.paf')
    with paf.open('w') as handle:
        subprocess.run(['minimap2', '-x', alignment_preset, '-c', '--cs=long', '--secondary=no',
                        '-t', '2', str(reference), str(path)], stdout=handle, check=True)
    for line in paf.read_text().splitlines():
        fields = line.split('\t')
        if int(fields[10]) < 500 or int(fields[11]) < 20 or int(fields[9]) / int(fields[10]) < 0.95:
            continue
        query = queries[fields[0]][int(fields[2]):int(fields[3])]
        if fields[4] == '-':
            query = query.translate(COMP)[::-1]
        target_name, ti, qi = fields[5], int(fields[7]), 0
        target = targets[target_name]
        cs = next(tag[5:] for tag in fields[12:] if tag.startswith('cs:Z:'))
        tokens = re.findall(r':\d+|=[A-Za-z]+|\*[A-Za-z]{2}|\+[A-Za-z]+|-[A-Za-z]+', cs)
        if ''.join(tokens) != cs:
            raise ValueError('Invalid cs tag')
        for token in tokens:
            op, value = token[0], token[1:].upper()
            size = int(value) if op == ':' else 1 if op == '*' else len(value)
            if op in ':=*':
                for offset in range(size):
                    base = query[qi + offset]
                    called[target_name][ti + offset] |= base in 'ACGT'
                    if base in 'ACGT' and target[ti + offset] in 'ACGT' and base != target[ti + offset]:
                        differences.append(dict(reference=target_name, reference_position=ti + offset + 1,
                                                reference_base=target[ti + offset], consensus_base=base))
                qi += size
                ti += size
            elif op == '+':
                qi += size
            elif op == '-':
                ti += size
        if qi != len(query) or ti != int(fields[8]):
            raise ValueError('cs/PAF spans disagree')
    sequences = list(queries.values())
    metrics = dict(case=label, length=sum(map(len, sequences)),
        called_bases=sum(sum(seq.count(base) for base in 'ACGT') for seq in sequences),
        ns=sum(seq.count('N') for seq in sequences),
        called_block_n50=n50([len(block) for seq in sequences for block in re.findall('[ACGT]+', seq)]),
        comparison_called_positions=sum(map(sum, called.values())),
        comparison_known_substitutions=len(differences))
    features = []
    if annotation:
        for line in annotation.read_text().splitlines():
            if line == '##FASTA':
                break
            if line.startswith('#') or not line.strip():
                continue
            fields = line.split('\t')
            if fields[2] != 'rRNA':
                continue
            chrom = fields[0] if fields[0] in called else next(iter(called)) if len(called) == 1 else None
            if chrom is None:
                raise ValueError('GFF/reference identifiers differ')
            start, end = int(fields[3]) - 1, int(fields[4])
            features.append(dict(start=start + 1, end=end, called_fraction=sum(called[chrom][start:end]) / (end - start)))
        metrics['rrna_features_ge_99pct_called'] = sum(row['called_fraction'] >= 0.99 for row in features)
        metrics['comparison_rrna_features'] = len(features)
    return dict(metrics=metrics, differences=differences, rrna=features,
                fasta=str(path.resolve()), fasta_sha256=hashlib.sha256(path.read_bytes()).hexdigest())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ['baseline', 'reference', 'outdir']:
        parser.add_argument('--' + name, type=Path, required=True)
    parser.add_argument('--candidate','--shovill',dest='candidate',type=Path,required=True)
    parser.add_argument('--candidate-label',default='shovill')
    parser.add_argument('--annotation', type=Path)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    cases = [compare(label, path, args.reference, args.annotation, args.outdir)
             for label,path in [('baseline',args.baseline),(args.candidate_label,args.candidate)]]
    result = dict(comparison=str(args.reference.resolve()), cases=cases,
                  limitation='One sample, matched reads and real GATK polishing. Comparison genome is not an independent truth set; rRNA representation does not prove copy number.')
    (args.outdir / 'polished_comparison.json').write_text(json.dumps(result, indent=2) + '\n')
    with (args.outdir / 'polished_comparison.tsv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(cases[0]['metrics']), delimiter='\t')
        writer.writeheader()
        writer.writerows(case['metrics'] for case in cases)
    print(json.dumps([case['metrics'] for case in cases], indent=2))


if __name__ == '__main__':
    main()
