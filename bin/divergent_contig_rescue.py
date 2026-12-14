#!/usr/bin/env python3
"""Propose anchored contig bridges and validate them with competitive, deduplicated reads.

No gene names or reference-panel membership enter candidate discovery. Only validated
PAF records are returned to the hybrid builder; its normal conflict handling remains.
"""
import argparse
import base64
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path
import re
import subprocess

DNA = str.maketrans('ACGTRYSWKMBDHVN', 'TGCAYRSWMKVHDBN')
CS = re.compile(r'(:\d+|=[A-Za-z]+|\*[A-Za-z]{2}|\+[A-Za-z]+|-[A-Za-z]+)')


def sha(value):
    return hashlib.sha256(value.encode()).hexdigest()


def fasta(path):
    records = {}
    name = None
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            name = line[1:].split()[0]
            if name in records:
                raise ValueError('Duplicate FASTA ID')
            records[name] = ''
        elif line.strip():
            if name is None:
                raise ValueError('Missing FASTA header')
            records[name] += line.strip().upper()
    return records


def write_fasta(path, records):
    with Path(path).open('w') as out:
        for name, sequence in records.items():
            out.write('>' + name + '\n')
            for start in range(0, len(sequence), 80):
                out.write(sequence[start:start + 80] + '\n')


def run(command, output=None):
    with open('tools.log', 'a') as log:
        if output:
            with open(output, 'w') as out:
                subprocess.run(command, stdout=out, stderr=log, check=True)
        else:
            subprocess.run(command, stdout=log, stderr=log, check=True)


def tags(fields):
    return {s.split(':', 2)[0]: s.split(':', 2)[2] for s in fields[12:]}


def bridge_pairs(anchors, covered):
    """Require adjacent unique collinear anchors surrounding genuinely missing evidence."""
    anchors = sorted(anchors, key=lambda a: a['qstart'])
    for left, right in zip(anchors, anchors[1:]):
        gap = right['qstart'] - left['qend']
        if not 100 <= gap <= 5000 or (left['target'], left['strand']) != (right['target'], right['strand']):
            continue
        if left['strand'] == '+':
            rgap = right['tstart'] - left['tend']
            start, end = left['tstart'], right['tend']
        else:
            rgap = left['tstart'] - right['tend']
            start, end = right['tstart'], left['tend']
        if not 0 <= rgap <= 5000 or abs(rgap - gap) > 1000:
            continue
        missing = sum(not any(s <= p < e for s, e in covered) for p in range(left['qend'], right['qstart']))
        if missing >= 100:
            yield left, right, start, end, missing


def correspondence(cs):
    """Candidate to reference positions and deletion junctions from a full local cs alignment."""
    mapping, deletions = {}, []
    qi = ti = 0
    tokens = CS.findall(cs)
    if ''.join(tokens) != cs:
        raise ValueError('Invalid cs')
    for token in tokens:
        op, value = token[0], token[1:]
        if op in ':=':
            size = int(value) if op == ':' else len(value)
            for i in range(size):
                mapping[qi + i] = ti + i
            qi += size
            ti += size
        elif op == '*':
            mapping[qi] = ti
            qi += 1
            ti += 1
        elif op == '+':
            qi += len(value)
        else:
            deletions.append((qi, ti, ti + len(value)))
            ti += len(value)
    return mapping, deletions, qi, ti


def prepare_tiles(args):
    tile_info, sequences = {}, {}
    for index,(name,sequence) in enumerate(fasta(args.contigs).items()):
        if len(sequence) < 1100:
            continue
        starts = list(range(0,len(sequence)-499,250))
        if starts[-1] != len(sequence)-500:
            starts.append(len(sequence)-500)
        for start in starts:
            key = 'tile_%s_%s' % (index,start)
            tile_info[key] = (name,start)
            sequences[key] = sequence[start:start+500]
    write_fasta(args.output,sequences)
    Path(args.info).write_text(json.dumps(tile_info)+'\n')


def finish_alignment(proposal, f, contigs, references):
    sequence,refseq = proposal['sequence'],proposal['reference']
    if f[4] != '+' or int(f[2]) != 0 or int(f[3]) != len(sequence) or int(f[7]) != 0 or int(f[8]) != len(refseq):
        return None
    cs = tags(f).get('cs','')
    mapping,deletions,qlen,tlen = correspondence(cs)
    if qlen != len(sequence) or tlen != len(refseq) or any(len(t)-1 > 20 for t in CS.findall(cs) if t[0] in '+-'):
        return None
    left,right = proposal['left_anchor'],proposal['right_anchor']
    f[:9] = [proposal['contig'],str(len(contigs[proposal['contig']])),str(proposal['qstart']),str(proposal['qend']),proposal['strand'],proposal['target'],str(len(references[proposal['target']])),str(proposal['reference_start']),str(proposal['reference_end'])]
    f[11] = str(min(left['mapq'],right['mapq']))
    proposal['paf'] = '\t'.join(f)
    return proposal


def propose(args):
    contigs, references = fasta(args.contigs), fasta(args.reference)
    tile_info, sequences = {}, {}
    for index, (name, sequence) in enumerate(contigs.items()):
        if len(sequence) < 1100:
            continue
        starts = list(range(0, len(sequence) - 499, 250))
        if starts[-1] != len(sequence) - 500:
            starts.append(len(sequence) - 500)
        for start in starts:
            key = 'tile_%s_%s' % (index, start)
            tile_info[key] = (name, start)
            sequences[key] = sequence[start:start + 500]
    anchors, covered = defaultdict(list), defaultdict(list)
    if args.anchors_paf:
        tile_info = json.loads(Path(args.tile_info).read_text())
    if sequences or args.anchors_paf:
        if not args.anchors_paf:
            write_fasta('anchors.fasta', sequences)
            run([args.minimap2, '-x', 'asm20', '-c', '--cs=long', '-t', str(args.cpus), '-N', '5', args.reference, 'anchors.fasta'], 'anchors.paf')
        for line in Path(args.anchors_paf or 'anchors.paf').read_text().splitlines():
            f = line.split('\t')
            if tags(f).get('tp') == 'S' or int(f[11]) < 20 or int(f[2]) != 0 or int(f[3]) != 500 or int(f[9])/int(f[10]) < .95:
                continue
            name, start = tile_info[f[0]]
            anchors[name].append(dict(qstart=start, qend=start+500, target=f[5], tstart=int(f[7]), tend=int(f[8]), strand=f[4], mapq=int(f[11]), identity=int(f[9])/int(f[10])))
    for line in Path(args.paf).read_text().splitlines():
        f = line.split('\t')
        if tags(f).get('tp') != 'S' and int(f[11]) >= args.min_mapq and int(f[10]) >= args.min_alignment and int(f[9])/int(f[10]) >= args.min_identity:
            covered[f[0]].append((int(f[2]), int(f[3])))
    proposals = []
    for name, rows in anchors.items():
        for left, right, start, end, missing in bridge_pairs(rows, covered[name]):
            qstart, qend = left['qstart'], right['qend']
            sequence = contigs[name][qstart:qend]
            if left['strand'] == '-':
                sequence = sequence.translate(DNA)[::-1]
            refseq = references[left['target']][start:end]
            if set(sequence + refseq) - set('ACGT'):
                continue
            proposal = dict(contig=name,target=left['target'],qstart=qstart,qend=qend,reference_start=start,reference_end=end,strand=left['strand'],sequence=sequence,reference=refseq,left_anchor=left,right_anchor=right,missing_query_bases=missing,contig_sha256=sha(contigs[name]),reference_sha256=sha(references[left['target']]))
            if not args.defer_local_alignment:
                write_fasta('candidate.fasta',{'candidate':sequence})
                write_fasta('template.fasta',{'template':refseq})
                run([args.minimap2,'-x','asm20','-c','--cs=long','--secondary=no','-z','10000,10000','-r','5000','-A','2','-B','3','-O','5,50','-E','2,1','--end-bonus','1000','template.fasta','candidate.fasta'],'bridge.paf')
                rows = [line.split('\t') for line in Path('bridge.paf').read_text().splitlines()]
                proposal = finish_alignment(proposal,rows[0],contigs,references) if len(rows)==1 else None
            if proposal:
                proposals.append(proposal)
    # Overlapping alternatives have ambiguous ownership and are left to ordinary mapping.
    proposals = [p for i,p in enumerate(proposals) if not any(i != j and p['target'] == o['target'] and p['reference_start'] < o['reference_end'] and o['reference_start'] < p['reference_end'] for j,o in enumerate(proposals))]
    if args.defer_local_alignment:
        Path('bridges').mkdir(exist_ok=True)
        # Keep an empty marker so an empty candidate folder stages reliably in Nextflow.
        Path('bridges/EMPTY').touch()
        for index,p in enumerate(proposals):
            p['bridge_id'] = 'bridge_%s' % index
            write_fasta('bridges/%s.candidate.fasta' % p['bridge_id'],{p['bridge_id']:p['sequence']})
            write_fasta('bridges/%s.template.fasta' % p['bridge_id'],{'template':p['reference']})
    Path(args.output).write_text(json.dumps(proposals,indent=2)+'\n')


def pileup_counts(text, reference):
    counts, i = Counter(), 0
    while i < len(text):
        base = text[i]
        if base == '^':
            i += 2
            continue
        if base == '$':
            i += 1
            continue
        if base in '+-':
            match = re.match(r'\d+', text[i+1:])
            if match is None:
                raise ValueError('Invalid pileup indel')
            i += 1 + len(match.group()) + int(match.group())
            continue
        if base in '.,':
            counts[reference.upper()] += 1
        elif base.upper() in 'ACGTN':
            counts[base.upper()] += 1
        elif base in '*#<>':
            counts['other'] += 1
        i += 1
    return counts


def spanning_fragments(sam, boundaries):
    continuous = {b: set() for b in boundaries}
    fragments = {b: set() for b in boundaries}
    for line in sam.splitlines():
        f = line.split('\t')
        if f[2] != 'candidate' or int(f[4]) < 20 or int(f[1]) & 0xF04:
            continue
        start = int(f[3])-1
        rp = start
        for length, op in re.findall(r'(\d+)([MIDNSHP=X])', f[5]):
            length = int(length)
            if op in 'M=X':
                for b in boundaries:
                    if rp+20 <= b <= rp+length-20:
                        continuous[b].add(f[0])
                        fragments[b].add(f[0])
                rp += length
            elif op in 'DN':
                rp += length
        if int(f[1]) & 2 and f[6] in ['=', 'candidate'] and int(f[8]) > 0:
            for b in boundaries:
                if start+20 <= b <= start+int(f[8])-20:
                    fragments[b].add(f[0])
    return continuous, fragments


def assess(proposal, evidence, sam):
    sequence, reference = proposal['sequence'], proposal['reference']
    mapping, deletions, _, _ = correspondence(tags(proposal['paf'].split('\t'))['cs'])
    diagnostics, body = [], []
    for q in range(500, len(sequence)-500):
        r = mapping.get(q)
        shared = r is not None and sequence[q] == reference[r]
        source = evidence['all' if shared else 'strict']
        counts = Counter(source.get(('candidate', q), {}))
        if r is not None:
            counts.update(source.get(('reference', r), {}))
        depth = sum(counts.values())
        fraction = counts[sequence[q]] / depth if depth else 0
        good = depth >= 5 and fraction >= .8
        body.append(good)
        if not shared:
            diagnostics.append(good)
    boundaries = [500, len(sequence)-500] + [q for q,_,_ in deletions]
    continuous, fragments = spanning_fragments(sam, boundaries)
    # Require read-spanning deletion support; template allele evidence counts against rescue.
    indel_checks = []
    for q, rstart, rend in deletions:
        alt = len(continuous[q])
        refdepth = max([sum(evidence['strict'].get(('reference', r), {}).values()) for r in range(rstart, rend)] or [0])
        indel_checks.append(alt >= 5 and alt / max(1, alt+refdepth) >= .8)
    metrics = dict(body_bases=len(body), body_supported_fraction=sum(body)/max(1,len(body)), diagnostic_sites=len(diagnostics), diagnostic_supported_fraction=sum(diagnostics)/max(1,len(diagnostics)), left_boundary_links=len(fragments[500]), right_boundary_links=len(fragments[len(sequence)-500]), indels_supported=all(indel_checks), read_source='host_filtered_trimmed', deduplicated=True, min_depth=5, min_base_quality=20, diagnostic_min_mapq=20, min_allele_fraction=.8)
    metrics['accepted'] = (metrics['body_supported_fraction'] >= .95 and len(diagnostics) >= 2 and metrics['diagnostic_supported_fraction'] >= .9 and metrics['left_boundary_links'] >= 5 and metrics['right_boundary_links'] >= 5 and metrics['indels_supported'])
    return metrics


def validate(args):
    proposals = json.loads(Path(args.proposals).read_text())
    proposed_count = len(proposals)
    if args.bridge_paf:
        local = defaultdict(list)
        for line in Path(args.bridge_paf).read_text().splitlines():
            fields = line.split('\t')
            local[fields[0]].append(fields)
        finished = []
        contigs = fasta(args.contigs)
        references = fasta(args.reference)
        for p in proposals:
            rows = local[p['bridge_id']]
            result = finish_alignment(p,rows[0],contigs,references) if len(rows)==1 else None
            if result:
                finished.append(result)
        proposals = finished
    original = Path(args.paf).read_text()
    reports, supplemental = [], []
    references = fasta(args.reference)
    for index, p in enumerate(proposals):
        directory = Path('candidate_%s' % index)
        directory.mkdir(exist_ok=True)
        background = dict(references)
        name = p['target']
        start, end = p['reference_start'], p['reference_end']
        background[name] = background[name][:start] + 'N'*(end-start) + background[name][end:]
        records = {'background_%s' % i: seq for i,seq in enumerate(background.values())}
        records.update(candidate=p['sequence'], reference=p['reference'])
        fa = str(directory/'competitive.fasta')
        write_fasta(fa, records)
        prefix = str(directory/'index')
        run(['bowtie2-build', '--threads', str(args.cpus), fa, prefix])
        command = ['bowtie2','--very-sensitive','--no-unal','-p',str(args.cpus),'-x',prefix]
        if len(args.reads) == 2:
            command += ['-1', args.reads[0], '-2', args.reads[1]]
        elif len(args.reads) == 1:
            command += ['-U', args.reads[0]]
        else:
            raise ValueError('Expected one or two read files')
        run(command, str(directory/'reads.sam'))
        run(['samtools','sort','-n','-@',str(args.cpus),'-o',str(directory/'names.bam'),str(directory/'reads.sam')])
        run(['samtools','fixmate','-m',str(directory/'names.bam'),str(directory/'mates.bam')])
        run(['samtools','sort','-@',str(args.cpus),'-o',str(directory/'sorted.bam'),str(directory/'mates.bam')])
        bam = str(directory/'dedup.bam')
        run(['samtools','markdup','-r',str(directory/'sorted.bam'),bam])
        run(['samtools','index',bam])
        run(['samtools','faidx',fa])
        bed = directory/'sites.bed'
        bed.write_text('candidate\t0\t%s\nreference\t0\t%s\n' % (len(p['sequence']),len(p['reference'])))
        evidence = {}
        for label,mq in [('all',0),('strict',20)]:
            output = str(directory/(label+'.pileup'))
            run(['samtools','mpileup','-A','-B','-Q','20','-q',str(mq),'--ff','0xF04','-d','100000','-f',fa,'-l',str(bed),bam],output)
            evidence[label] = {}
            for line in Path(output).read_text().splitlines():
                f = line.split('\t')
                evidence[label][f[0],int(f[1])-1] = pileup_counts(f[4],f[2])
        with open('tools.log','a') as log:
            sam = subprocess.check_output(['samtools','view',bam,'candidate'],stderr=log,text=True)
        metrics = assess(p,evidence,sam)
        metrics['read_source'] = args.read_source
        report = {k:v for k,v in p.items() if k not in ['sequence','reference']}
        report['validation'] = metrics
        reports.append(report)
        if metrics['accepted']:
            payload = dict(schema='ct-read-validated-bridge-v1', paf_sha256=sha(p['paf']), contig_sha256=p['contig_sha256'],reference_sha256=p['reference_sha256'],left_anchor=p['left_anchor'],right_anchor=p['right_anchor'],validation=metrics)
            encoded = base64.urlsafe_b64encode(json.dumps(payload,sort_keys=True).encode()).decode()
            supplemental.append(p['paf']+'\trv:Z:'+encoded)
    Path(args.output).write_text(original.rstrip('\n') + ('\n' if original else '') + ''.join(line+'\n' for line in supplemental))
    Path(args.report).write_text(json.dumps(dict(proposed=proposed_count, local_alignment_rejected=proposed_count-len(proposals), accepted=len(supplemental), read_source=args.read_source,candidates=reports),indent=2)+'\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    p = commands.add_parser('tiles')
    for name in ['contigs','output','info']:
        p.add_argument('--'+name,required=True)
    p = commands.add_parser('propose')
    for name in ['contigs','reference','paf','output']:
        p.add_argument('--'+name,required=True)
    p.add_argument('--minimap2',default='minimap2')
    p.add_argument('--anchors-paf')
    p.add_argument('--tile-info')
    p.add_argument('--defer-local-alignment',action='store_true')
    p.add_argument('--min-mapq',type=int,default=20)
    p.add_argument('--min-identity',type=float,default=.95)
    p.add_argument('--min-alignment',type=int,default=500)
    p.add_argument('--cpus',type=int,default=2)
    p = commands.add_parser('validate')
    for name in ['proposals','reference','paf','output','report']:
        p.add_argument('--'+name,required=True)
    p.add_argument('--reads',nargs='+',required=True)
    p.add_argument('--bridge-paf')
    p.add_argument('--contigs')
    p.add_argument('--cpus',type=int,default=2)
    p.add_argument('--read-source',choices=['host_filtered_trimmed','ct_extracted_benchmark'],default='host_filtered_trimmed')
    args = parser.parse_args()
    {'tiles':prepare_tiles,'propose':propose,'validate':validate}[args.command](args)


if __name__ == '__main__':
    main()
