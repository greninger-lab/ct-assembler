#!/usr/bin/env python3
"""Audit jointly called consensus SNP differences using each arm's mapping BAM.

The BAMs map to different hybrid references. Translate consensus positions
through gapped alignments before extracting quality-filtered pileups. This is
an audit of existing alignments, not independent truth or variant validation.
"""
import argparse
import importlib.util
import json
from pathlib import Path
from output_paths import published_sample_file
import re
import shutil
import subprocess

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('gap', ROOT/'bin/gap_fill.py')
gap = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gap)
COMP = str.maketrans('ACGT', 'TGCA')


def positions(paf, requested, from_query=True):
    """Map requested 1-based positions; exclude inconsistent placements."""
    placements = {position: set() for position in requested}
    for line in paf.read_text().splitlines():
        f = line.split('\t')
        if int(f[10]) < 500 or int(f[11]) < 20:
            continue
        qi, ti = 0, int(f[7])
        cs = next(tag[5:] for tag in f[12:] if tag.startswith('cs:Z:'))
        tokens = re.findall(r':\d+|=[A-Za-z]+|\*[A-Za-z]{2}|\+[A-Za-z]+|-[A-Za-z]+', cs)
        if ''.join(tokens) != cs:
            raise ValueError('Invalid cs tag')
        for token in tokens:
            op = token[0]
            size = int(token[1:]) if op == ':' else 1 if op == '*' else len(token)-1
            if op in ':=*':
                for p in requested:
                    if from_query:
                        offset = p-1-int(f[2])-qi if f[4]=='+' else int(f[3])-p-qi
                    else:
                        offset = p-1-ti
                    if 0 <= offset < size:
                        other = ti+offset+1 if from_query else int(f[2])+qi+offset+1 if f[4]=='+' else int(f[3])-qi-offset
                        placements[p].add((f[5] if from_query else f[0], other, f[4]))
                qi += size
                ti += size
            elif op == '+':
                qi += size
            else:
                ti += size
        if qi != int(f[3])-int(f[2]) or ti != int(f[8]):
            raise ValueError('cs/PAF span mismatch')
    return {p: next(iter(values)) for p, values in placements.items() if len(values)==1}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workdir', type=Path, required=True)
    parser.add_argument('--comparison', type=Path)
    parser.add_argument('--minimap2', type=Path, default=shutil.which('minimap2'))
    args = parser.parse_args()
    root = args.workdir.resolve()
    if not args.minimap2 or not shutil.which('samtools'):
        parser.error('Provide minimap2 and install samtools')
    data = json.loads((args.comparison or root/'comparison.json').read_text())
    cases = data if isinstance(data, list) else data['cases']
    result = []
    for case in cases:
        sample = case['sample']
        paired = case.get('paired_comparison', case.get('paired'))
        differences = paired['differences']
        out = root/'read_support'/sample
        out.mkdir(parents=True, exist_ok=True)
        if not differences:
            result.append(dict(sample=sample, jointly_called_substitutions=0, sites=[]))
            continue
        baseline_positions = {d['reference_position'] for d in differences}
        pair_paf = out/'paired.paf'
        with pair_paf.open('w') as h:
            subprocess.run([str(args.minimap2),'-x','asm5','-c','--cs=long','--secondary=no','-t','2',
                str(root/f'polished/consensus/{sample}_spades.consensus.fa'),
                str(root/f'polished/consensus/{sample}_unicycler.consensus.fa')], stdout=h, check=True)
        candidate_positions = positions(pair_paf, baseline_positions, False)
        audits = {}
        for assembler in ['spades','unicycler']:
            name = sample+'_'+assembler
            reference = published_sample_file(root/f'polished/assembly/hybrid/{name}/{name}.hybrid.fasta')
            requested = baseline_positions if assembler=='spades' else {v[1] for v in candidate_positions.values()}
            paf = out/(assembler+'.to_hybrid.paf')
            with paf.open('w') as h:
                subprocess.run([str(args.minimap2),'-x','asm5','-c','--cs=long','--secondary=no','-t','2',
                    str(reference),str(root/f'polished/consensus/{name}.consensus.fa')], stdout=h, check=True)
            mapped = positions(paf, requested)
            bed = out/(assembler+'.bed')
            bed.write_text(''.join(f'{chrom}\t{p-1}\t{p}\n' for chrom,p,strand in sorted(set(mapped.values()))))
            bams = {p.resolve() for p in (root/'polishing_run/work').rglob(name+'.final.bam')}
            if len(bams)!=1:
                raise ValueError(f'Expected one unique final BAM for {name}; found {len(bams)}')
            bam = next(iter(bams))
            pileup = out/(assembler+'.pileup')
            with pileup.open('w') as h:
                if mapped:
                    subprocess.run(['samtools','mpileup','-B','-Q','20','-q','20','--ff','0xF04','-d','100000',
                        '-f',str(reference),'-l',str(bed),str(bam)], stdout=h, check=True)
            counts = {}
            for line in pileup.read_text().splitlines():
                fields = line.split('\t')
                bases, indels = gap.pileup_counts(fields[4], fields[2].upper())
                counts[(fields[0],int(fields[1]))] = dict(counts=dict(bases), indel_observations=indels, pileup_depth=int(fields[3]))
            audits[assembler] = dict(bam=str(bam), reference=str(reference), mapped=mapped, counts=counts)
        sites = []
        for d in differences:
            p = d['reference_position']
            row = dict(d)
            for assembler,base in [('spades',d['reference_base']),('unicycler',d['consensus_base'])]:
                q = p if assembler=='spades' else candidate_positions.get(p,('',None,''))[1]
                if assembler=='unicycler' and candidate_positions.get(p,('',None,''))[2]=='-':
                    base = base.translate(COMP)
                placement = audits[assembler]['mapped'].get(q)
                evidence = dict(status='UNMAPPED_POSITION')
                if placement:
                    chrom,pos,strand = placement
                    observed = audits[assembler]['counts'].get((chrom,pos), dict(counts={},pileup_depth=0,indel_observations=0))
                    expected = base if strand=='+' else base.translate(COMP)
                    total = sum(observed['counts'].get(b,0) for b in 'ACGT')
                    evidence = dict(status='ASSESSED',hybrid_contig=chrom,hybrid_position=pos, strand=strand,**observed,
                        consensus_base_in_hybrid_orientation=expected,consensus_base_fraction=observed['counts'].get(expected,0)/total if total else None)
                row[assembler] = evidence
            sites.append(row)
        result.append(dict(sample=sample,jointly_called_substitutions=len(differences),sites=sites,
            inputs={a:{key:audits[a][key] for key in ['bam','reference']} for a in audits}))
    (root/'read_support.json').write_text(json.dumps(dict(cases=result,
        policy='Existing deduplicated BAMs; BAQ disabled, MQ>=20, BQ>=20, flags 0xF04 excluded. No realignment to an independent reference; mapping and mixed-strain bias remain.'),indent=2)+'\n')
    print('Read-support audit: '+str(root/'read_support.json'))


if __name__ == '__main__':
    main()
