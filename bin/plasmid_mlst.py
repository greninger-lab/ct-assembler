#!/usr/bin/env python3
"""Exact eight-locus plasmid typing from a masked, circular-aware consensus.

Reads a claMLST SQLite database without migrations or writes. BLAT locates
complete loci; only exact, unambiguous registered alleles can assign an ST.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import sqlite3
import subprocess

LOCI = tuple(f'CHLAM{i:04d}' for i in range(895, 903))
SCHEME = 'PubMLST Chlamydiales Plasmid MLST (40)'
SCHEME_URL = 'https://rest.pubmlst.org/db/pubmlst_chlamydiales_seqdef/schemes/40'
COMPLEMENT = str.maketrans('ACGTN', 'TGCAN')


def sha_file(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def fasta(path):
    records, name = {}, None
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            name = line[1:].split()[0]
            if not name or name in records:
                raise ValueError('Invalid or duplicate FASTA identifier')
            records[name] = ''
        elif line.strip():
            if name is None:
                raise ValueError('Sequence before FASTA header')
            records[name] += line.strip().upper()
    if not records or any(not value or set(value) - set('ACGTN') for value in records.values()):
        raise ValueError('Expected nonempty ACGTN plasmid FASTA')
    return records


def read_database(path):
    path = Path(path)
    if not path.is_file():
        raise ValueError('Plasmid MLST database is not readable inside the task container: ' + str(path))
    alleles = {gene: {} for gene in LOCI}
    profiles, info = {}, {}
    with sqlite3.connect(path.resolve().as_uri() + '?mode=ro', uri=True) as database:
        database.row_factory = sqlite3.Row
        tables = {row[0] for row in database.execute("SELECT name FROM sqlite_master WHERE type='table'")}
        if not {'sequences', 'mlst'} <= tables:
            raise ValueError('Expected a claMLST SQLite allele/profile database for scheme 40')
        for row in database.execute('SELECT gene, allele, sequence FROM sequences'):
            gene = str(row['gene']).upper()
            if gene not in alleles:
                raise ValueError('Database locus set is not plasmid scheme 40: ' + gene)
            allele, sequence = int(row['allele']), str(row['sequence']).upper()
            if allele < 1 or not sequence or set(sequence) - set('ACGT'):
                raise ValueError('Expected positive allele IDs and unambiguous complete allele sequences')
            if allele in alleles[gene] and alleles[gene][allele] != sequence:
                raise ValueError('Conflicting sequences for a registered allele')
            alleles[gene][allele] = sequence
        if any(not values for values in alleles.values()):
            raise ValueError('Plasmid MLST database must contain all eight CHLAM0895–CHLAM0902 loci')
        for row in database.execute('SELECT st, gene, allele FROM mlst'):
            st, gene, allele = int(row['st']), str(row['gene']).upper(), int(row['allele'])
            if st < 1 or gene not in alleles or allele not in alleles[gene]:
                raise ValueError('Invalid ST or missing registered allele in database profile')
            profile = profiles.setdefault(st, {})
            if gene in profile and profile[gene] != allele:
                raise ValueError('Conflicting alleles in one ST profile')
            profile[gene] = allele
        if not profiles or any(set(profile) != set(LOCI) for profile in profiles.values()):
            raise ValueError('Every plasmid ST profile must contain exactly eight registered loci')
        if 'mlst_type' in tables:
            row = database.execute("SELECT * FROM mlst_type WHERE name='cla'").fetchone()
            if row is not None:
                info = dict(row)
                description = str(info.get('mlst') or '').strip().lower()
                if description and description not in ['plasmid mlst', '40', SCHEME_URL.lower()]:
                    raise ValueError('Database metadata describes a different MLST scheme: ' + description)
    info.update(database_path=str(path), database_sha256=sha_file(path), scheme=SCHEME,
                scheme_url=SCHEME_URL, locus_set_validated=True,
                database_version=str(info.get('version') or ''))
    return alleles, profiles, info


def parse_psl(path, queries, sequence, identity):
    """Group duplicate circular placements, preserving genuinely distinct loci."""
    length = len(sequence)
    hits = {gene: [] for gene in LOCI}
    for line in Path(path).read_text().splitlines():
        if not line.strip():
            continue
        fields = line.split('\t')
        if len(fields) != 21:
            raise ValueError('Expected header-free 21-column BLAT PSL')
        name = fields[9]
        if name not in queries:
            raise ValueError('Unexpected allele query in PSL')
        gene, allele, query = queries[name]
        qsize, qstart, qend = map(int, fields[10:13])
        tsize, start, end = map(int, fields[14:17])
        sizes = [int(value) for value in fields[18].rstrip(',').split(',')]
        if qsize != len(query) or tsize != 2 * length or not 0 <= start < end <= tsize:
            raise ValueError('PSL/FASTA coordinates disagree')
        if end - start > length:
            # BLAT may chain fragments from separate copies of the doubled target.
            # Such placements do not describe a locus within one circular molecule.
            continue
        if not 0 <= qstart < qend <= qsize or len(sizes) != int(fields[17]):
            raise ValueError('Invalid PSL query span or block count')
        qblocks = [int(value) for value in fields[19].rstrip(',').split(',')]
        tblocks = [int(value) for value in fields[20].rstrip(',').split(',')]
        if fields[13] != 'plasmid_target' or len(qblocks) != len(sizes) or len(tblocks) != len(sizes):
            raise ValueError('Unexpected PSL target or block coordinates')
        if any(size <= 0 or qb < 0 or qb + size > qsize or tb < start or tb + size > end
               for size, qb, tb in zip(sizes, qblocks, tblocks)):
            raise ValueError('PSL block outside sequence bounds')
        matches, mismatches, repeats, unknown = map(int, fields[:4])
        fraction = (matches + repeats) / max(1, matches + mismatches + repeats + unknown)
        if fraction < identity:
            continue
        strand = fields[8]
        extracted = (sequence * 2)[start:end]
        if strand == '-':
            extracted = extracted.translate(COMPLEMENT)[::-1]
        elif strand != '+':
            raise ValueError('Expected untranslated DNA PSL strand')
        score = matches + repeats - mismatches - 5 * (int(fields[4]) + int(fields[6]))
        full = qstart == 0 and qend == qsize and sum(sizes) / qsize >= 0.95
        hits[gene].append(dict(gene=gene, query_allele=allele, start=start % length,
            span=end - start, strand=strand, sequence=extracted, full=full,
            aligned_fraction=sum(sizes) / qsize, identity=fraction, score=score))
    return hits


def call_locus(gene, hits, alleles):
    row = dict(locus=gene, status='NOT_RECOVERED', allele='', complete=False,
               candidates=[], start=None, span=None, strand='', sequence_sha256='')
    if not hits:
        return row, None
    rank = lambda hit: (hit['score'], hit['full'], hit['identity'], hit['aligned_fraction'])
    # Catalog alleles can have different lengths/termini. A longer near-match
    # must not outrank a complete exact registered allele on raw alignment score.
    exact = [hit for hit in hits if hit['full'] and hit['sequence'] in alleles.values()]
    best = max(map(rank, hits))
    selected = exact if exact else [hit for hit in hits if rank(hit) == best]
    candidates = { (hit['start'], hit['span'], hit['strand'], hit['sequence']): hit
                   for hit in selected }
    if len(candidates) != 1:
        row.update(status='AMBIGUOUS_LOCUS', candidates=[dict(start=h['start'],span=h['span'],strand=h['strand'])
                   for h in candidates.values()])
        return row, None
    hit = next(iter(candidates.values()))
    sequence = hit['sequence']
    row.update(start=hit['start'], span=hit['span'], strand=hit['strand'],
        aligned_fraction=hit['aligned_fraction'], identity=hit['identity'],
        sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest())
    if not hit['full']:
        row['status'] = 'PARTIAL_LOCUS'
        return row, None
    if set(sequence) - set('ACGT'):
        row['status'] = 'MASKED_LOCUS'
        return row, None
    known = sorted(allele for allele, reference in alleles.items() if reference == sequence)
    row['complete'] = True
    if len(known) == 1:
        row.update(status='EXACT_ALLELE', allele=str(known[0]))
    elif len(known) > 1:
        row.update(status='AMBIGUOUS_ALLELE', candidates=known)
    else:
        row['status'] = 'NOVEL_ALLELE_CANDIDATE'
    return row, sequence


def resolve_profile(loci, profiles, detection):
    if detection != 'detected':
        return 'INSUFFICIENT_PLASMID_EVIDENCE', '', []
    if any(row['status'] in ['AMBIGUOUS_LOCUS','AMBIGUOUS_ALLELE'] for row in loci):
        return 'AMBIGUOUS_PROFILE', '', []
    if any(not row['complete'] for row in loci):
        return 'PARTIAL_PROFILE', '', []
    if any(row['status'] == 'NOVEL_ALLELE_CANDIDATE' for row in loci):
        return 'NOVEL_ALLELE_CANDIDATE', '', []
    profile = {row['locus']:int(row['allele']) for row in loci}
    candidates = sorted(st for st, registered in profiles.items() if registered == profile)
    if len(candidates) == 1:
        return 'ASSIGNED', str(candidates[0]), candidates
    if not candidates:
        return 'UNREGISTERED_PROFILE', '', []
    return 'AMBIGUOUS_PROFILE', '', candidates


def write_results(args, detection, status, st, loci, info, sequences, candidates):
    row = dict(sample=args.sample, plasmid_mlst_status=status, plasmid_mlst_st=st,
        plasmid_mlst_scheme=SCHEME,
        plasmid_mlst_loci_exact=sum(item['status']=='EXACT_ALLELE' for item in loci),
        plasmid_mlst_loci_complete=sum(item['complete'] for item in loci),
        plasmid_mlst_profile=';'.join(item['locus']+'='+(item['allele'] or '?') for item in loci),
        plasmid_mlst_database_version=info.get('database_version',''),
        plasmid_mlst_database_sha256=info.get('database_sha256',''))
    table = dict(row, **{item['locus']:item['allele'] for item in loci})
    with Path(f'{args.sample}.plasmid.mlst.tsv').open('w',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(table),delimiter='\t');writer.writeheader();writer.writerow(table)
    with Path(f'{args.sample}.plasmid.mlst.loci.tsv').open('w',newline='') as handle:
        fields=['locus','status','allele','complete','start','span','strand','sequence_sha256']
        writer=csv.DictWriter(handle,fieldnames=fields,delimiter='\t',extrasaction='ignore');writer.writeheader();writer.writerows(loci)
    with Path(f'{args.sample}.plasmid.mlst.alleles.fasta').open('w') as handle:
        for gene, sequence in sequences.items():
            handle.write(f'>{args.sample}_{gene}\n{sequence}\n')
    Path(f'{args.sample}.plasmid.mlst.json').write_text(json.dumps(dict(sample=args.sample,summary=row,
        detection=detection,loci=loci,database=info,compatible_sts=candidates,
        interpretation='An ST requires eight exact unambiguous registered alleles and a unique complete database profile. Novel candidates are relative to this database and require curation; partial or masked loci never assign an ST. Plasmid ST is separate from chromosome ST or ompA genovar.'),indent=2)+'\n')


def run(args):
    with Path(args.plasmid_report).open() as handle:
        reports=list(csv.DictReader(handle,delimiter='\t'))
    if len(reports)!=1 or reports[0]['sample']!=args.sample:
        raise ValueError('Plasmid report/sample mismatch')
    detection=reports[0]['detection']
    if detection not in ['detected','insufficient_evidence','not_detected']:
        raise ValueError('Unexpected plasmid detection status')
    records=fasta(args.consensus)
    loci=[dict(locus=gene,status='NOT_EVALUATED',allele='',complete=False,candidates=[],
               start=None,span=None,strand='',sequence_sha256='') for gene in LOCI]
    info=dict(database_path=args.database,scheme=SCHEME,scheme_url=SCHEME_URL)
    if detection=='not_detected':
        return write_results(args,detection,'NOT_DETECTED','',loci,info,{},[])
    if len(records)!=1:
        return write_results(args,detection,'MULTIPLE_PLASMID_SEQUENCES','',loci,info,{},[])
    sequence=next(iter(records.values()))
    if not any(base in sequence for base in 'ACGT'):
        return write_results(args,detection,'NO_CALLABLE_SEQUENCE','',loci,info,{},[])
    alleles,profiles,info=read_database(args.database)
    queries={}
    with Path('plasmid_mlst.queries.fasta').open('w') as handle:
        for gene, values in alleles.items():
            for allele, reference in values.items():
                identifier=f'{gene}_{allele}'
                queries[identifier]=(gene,allele,reference)
                handle.write(f'>{identifier}\n{reference}\n')
    Path('plasmid_mlst.target.fasta').write_text('>plasmid_target\n'+sequence*2+'\n')
    subprocess.run(['blat','-noHead','-fine','-minIdentity='+str(round(args.min_identity*100)),
        'plasmid_mlst.target.fasta','plasmid_mlst.queries.fasta','plasmid_mlst.psl'],check=True)
    hits=parse_psl('plasmid_mlst.psl',queries,sequence,args.min_identity)
    loci,sequences=[],{}
    for gene in LOCI:
        result,extracted=call_locus(gene,hits[gene],alleles[gene]);loci.append(result)
        if extracted is not None:sequences[gene]=extracted
    status,st,candidates=resolve_profile(loci,profiles,detection)
    write_results(args,detection,status,st,loci,info,sequences,candidates)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ['sample','consensus','plasmid-report','database']:
        parser.add_argument('--'+name,required=True)
    parser.add_argument('--min-identity',type=float,default=0.95)
    args=parser.parse_args()
    if not 0.9<=args.min_identity<=1:parser.error('Locus-discovery identity must be between 0.9 and 1')
    run(args)


if __name__=='__main__':main()
