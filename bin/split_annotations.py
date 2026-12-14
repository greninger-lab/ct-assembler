#!/usr/bin/env python3
"""Export individual annotated replicons and their jointly mapped reads."""
import argparse
import json
from pathlib import Path
import re
import subprocess
import tempfile
from urllib.parse import unquote


def fasta_records(path):
    records = {}
    name = None
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            name = line[1:].split()[0]
            if name in records:
                raise ValueError('Duplicate FASTA ID: ' + name)
            records[name] = ''
        elif line.strip():
            if name is None:
                raise ValueError('Sequence before FASTA header')
            records[name] += line.strip()
    return records


def genbank_records(path):
    records = {}
    lines = []
    for line in Path(path).read_text().splitlines(keepends=True):
        lines.append(line)
        if line.strip() == '//':
            text = ''.join(lines)
            identifiers = re.findall(r'^VERSION\s+(\S+)', text, re.M)
            if not identifiers:
                identifiers = re.findall(r'^LOCUS\s+(\S+)', text, re.M)
            if len(identifiers) != 1 or identifiers[0] in records:
                raise ValueError('Missing or duplicate GenBank identifier')
            records[identifiers[0]] = text
            lines = []
    if any(line.strip() for line in lines):
        raise ValueError('Unterminated GenBank record')
    return records


def replicon(sample, identifier):
    if identifier == sample:
        return 'chromosome', sample + '.chromosome'
    for role in ['chromosome', 'plasmid']:
        suffix = identifier.removeprefix(sample + '_')
        if identifier.startswith(sample + '_') and re.fullmatch(role + r'(?:_\d+)?', suffix):
            return role, sample + '.' + suffix
    raise ValueError('Unexpected annotation identifier: ' + identifier)


def split_gff(lines, identifier, sequence):
    output = []
    embedded = False
    for line in lines:
        if line == '##FASTA':
            embedded = True
            break
        if line.startswith('##sequence-region '):
            if unquote(line.split()[1]) == identifier:
                output.append(line)
        elif line.startswith('#') or not line:
            output.append(line)
        elif unquote(line.split('\t', 1)[0]) == identifier:
            output.append(line)
    if embedded:
        output += ['##FASTA', '>' + identifier, sequence]
    return '\n'.join(output) + '\n'


def split_bam(bam, identifier, length, output):
    """Re-encode SAM IDs after reducing the header to the retained reference."""
    external_mates = 0
    with tempfile.TemporaryDirectory(prefix='annotation-split-') as temporary:
        raw = Path(temporary) / 'joint.sam'
        selected = Path(temporary) / 'selected.sam'
        with raw.open('w') as handle:
            subprocess.run(['samtools', 'view', '-h', '-F', '4', str(bam), identifier], stdout=handle, check=True)
        found = False
        with raw.open() as source, selected.open('w') as target:
            for line in source:
                if line.startswith('@SQ\t'):
                    fields = dict(value.split(':', 1) for value in line.rstrip().split('\t')[1:])
                    if fields['SN'] != identifier:
                        continue
                    if int(fields['LN']) != length:
                        raise ValueError('BAM/FASTA length mismatch: ' + identifier)
                    found = True
                elif not line.startswith('@'):
                    fields = line.rstrip().split('\t')
                    if fields[2] != identifier:
                        raise ValueError('Unexpected reference in extracted alignment')
                    if fields[6] not in ['*', '=', identifier]:
                        # Its mate remains outside this exported BAM. Preserve the
                        # alignment but remove a dangling mate reference.
                        fields[1] = str((int(fields[1]) | 8) & ~2)
                        fields[6:9] = ['*', '0', '0']
                        fields[11:] = [v for v in fields[11:] if not v.startswith(('MC:', 'MQ:'))]
                        external_mates += 1
                    line = '\t'.join(fields) + '\n'
                target.write(line)
        if not found:
            raise ValueError('Reference absent from BAM header: ' + identifier)
        subprocess.run(['samtools', 'view', '-b', '-o', str(output), str(selected)], check=True)
    subprocess.run(['samtools', 'index', str(output)], check=True)
    subprocess.run(['samtools', 'quickcheck', str(output)], check=True)
    return external_mates


def export(sample, fasta, gff, genbank, bam, outdir):
    sequences = fasta_records(fasta)
    annotations = genbank_records(genbank)
    if not sequences or set(sequences) != set(annotations):
        raise ValueError('GenBank and nucleotide FASTA identifiers differ')
    gff_lines = Path(gff).read_text().splitlines()
    output = Path(outdir)
    manifest = []
    for identifier, sequence in sequences.items():
        role, prefix = replicon(sample, identifier)
        folder = output / role
        folder.mkdir(parents=True, exist_ok=True)
        (folder / (prefix + '.fna')).write_text('>' + identifier + '\n' + sequence + '\n')
        (folder / (prefix + '.gbff')).write_text(annotations[identifier])
        (folder / (prefix + '.gff3')).write_text(split_gff(gff_lines, identifier, sequence))
        target_bam = folder / (prefix + '.annotation.bam')
        external_mates = split_bam(bam, identifier, len(sequence), target_bam)
        manifest.append(dict(sequence_id=identifier, role=role, length=len(sequence),
                             prefix=prefix, external_mate_links_removed=external_mates))
    (output / (sample + '.annotation_exports.json')).write_text(json.dumps(dict(
        sample=sample, mapping='Joint chromosome/plasmid alignment; exported without remapping',
        genbank='Original per-sequence records; any genome-wide annotation comments describe the joint Bakta run',
        replicons=manifest), indent=2) + '\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ['sample', 'fasta', 'gff', 'genbank', 'bam']:
        parser.add_argument('--' + flag, required=True)
    parser.add_argument('--outdir', default='.')
    args = parser.parse_args()
    export(args.sample, args.fasta, args.gff, args.genbank, args.bam, args.outdir)


if __name__ == '__main__':
    main()
