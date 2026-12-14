#!/usr/bin/env python3
"""Download a quality-curated panel of complete C. trachomatis RefSeq chromosomes."""
import argparse
import csv
from datetime import datetime, timezone
import gzip
import json
from pathlib import Path
import re
import tempfile
import time
import urllib.parse
import urllib.request

from update_plasmid_panel import request, digest, BASE

QUERY = ('txid813[Organism:exp] AND srcdb_refseq[PROP] AND '
         '("complete genome"[Title] OR "complete sequence"[Title]) NOT plasmid[Title]')
STEM = 'ct_refseq_high_confidence'


def fetch_assembly_links(ids):
    """Repeated IDs preserve per-record links instead of a pooled association."""
    params = dict(tool='ct-assembler', dbfrom='nuccore', db='assembly', id=ids, retmode='json')
    url = BASE + 'elink.fcgi?' + urllib.parse.urlencode(params, doseq=True)
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=120) as response:
                data = response.read()
            time.sleep(0.4)
            return json.loads(data)
        except (OSError, TimeoutError):
            if attempt == 3:
                raise
            time.sleep(2 ** attempt)


def assembly_index(links, summary):
    """Resolve individual Nuccore links; never assign a pooled link to several records."""
    result = summary['result']
    index = {}
    for link in links['linksets']:
        if len(link.get('ids', [])) != 1:
            raise ValueError('Expected separate Assembly links for each Nuccore UID')
        uid = str(link['ids'][0])
        if uid in index:
            raise ValueError('Duplicate Assembly link response: ' + uid)
        ids = {str(value) for item in link.get('linksetdbs', [])
               if item['dbto'] == 'assembly' for value in item['links']}
        if len(ids) > 1:
            raise ValueError('Ambiguous Assembly association: ' + uid)
        assembly_uid = next(iter(ids), None)
        if assembly_uid is not None and assembly_uid not in result:
            raise ValueError('Missing linked Assembly summary: ' + assembly_uid)
        index[uid] = result[assembly_uid] if assembly_uid else None
    return index


def assembly_exclusion(record):
    if record is None:
        return 'missing_assembly_metadata'
    if record.get('assemblystatus') != 'Complete Genome':
        return 'not_complete_genome_assembly'
    if str(record.get('speciestaxid')) != '813':
        return 'not_Ct_assembly'
    if 'latest_refseq' not in record.get('propertylist', []):
        return 'not_latest_refseq'
    if record.get('exclfromrefseq'):
        return 'assembly_excluded_from_refseq'
    if record.get('anomalouslist'):
        return 'anomalous_assembly'
    return ''


def fasta_records(text):
    records = {}
    name = None
    for line in text.splitlines():
        if line.startswith('>'):
            name = line[1:].split()[0]
            if name in records:
                raise ValueError('Duplicate FASTA accession: ' + name)
            records[name] = []
        elif line.strip():
            if name is None:
                raise ValueError('Sequence before FASTA header')
            records[name].append(line.strip().upper())
    return {name: ''.join(parts) for name, parts in records.items()}


def curate(text, summary, search, outdir, date, links, assembly_summary, curation_date=None):
    sequences = fasta_records(text)
    result = summary['result']
    uids = result['uids']
    if len(uids) != int(search['esearchresult']['count']) or len(sequences) != len(uids):
        raise ValueError('Search, metadata and FASTA counts differ; refusing replacement')
    assemblies = assembly_index(links, assembly_summary)
    rows, representatives = [], {}
    for uid in sorted(uids, key=lambda uid: result[uid]['accessionversion']):
        record = result[uid]
        accession, title = record['accessionversion'], record['title']
        sequence = sequences[accession]
        assembly = assemblies.get(str(uid))
        if len(sequence) != record['slen']:
            raise ValueError('Truncated FASTA: ' + accession)
        reason = ''
        if not accession.startswith(('NC_', 'NZ_')) or len(sequence) < 500000:
            reason = 'not_complete_chromosome'  # Excludes complete RNA genes matched by title.
        elif not re.match(r'^Chlamydia trachomatis(?:\s|,)', title) or 'plasmid' in title.lower():
            reason = 'not_Ct_chromosome'
        elif not re.search(r'complete (genome|sequence)', title, re.I):
            reason = 'not_complete_chromosome'
        elif set(sequence) - set('ACGTRYSWKMBDHVN'):
            reason = 'non_DNA_sequence'
        elif set(sequence) - set('ACGT'):
            reason = 'ambiguous_bases'
        else:
            reason = assembly_exclusion(assembly)
        checksum = digest(sequence.encode())
        representative = representatives.setdefault(checksum, accession) if not reason else ''
        rows.append(dict(download_date_utc=date, accession_version=accession,
            status='excluded' if reason else 'retained' if representative == accession else 'exact_duplicate',
            representative_accession=representative, exclusion_reason=reason, length=len(sequence),
            taxid=record['taxid'], sequence_sha256=checksum, title=title,
            ambiguous_bases=sum(base not in 'ACGT' for base in sequence),
            assembly_accession=assembly.get('assemblyaccession', '') if assembly else '',
            assembly_level=assembly.get('assemblystatus', '') if assembly else '',
            latest_refseq=bool(assembly and 'latest_refseq' in assembly.get('propertylist', [])),
            assembly_species_taxid=assembly.get('speciestaxid', '') if assembly else '',
            refseq_exclusion_reasons=';'.join(assembly.get('exclfromrefseq', [])) if assembly else '',
            assembly_anomalies=';'.join(assembly.get('anomalouslist', [])) if assembly else '',
            ncbi_url='https://www.ncbi.nlm.nih.gov/nuccore/' + accession))
    retained = [r for r in rows if r['status'] == 'retained']
    if not retained or not any(r['accession_version'] == 'NC_000117.1' for r in retained):
        raise ValueError('No eligible chromosomes or missing NC_000117.1; refusing replacement')
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=outdir) as tmp:
        directory = Path(tmp)
        fasta = directory / (STEM + '.fasta.gz')
        with fasta.open('wb') as file, gzip.GzipFile(fileobj=file, mode='wb', filename='', mtime=0) as zipped:
            for row in retained:
                sequence = sequences[row['accession_version']]
                zipped.write(('>' + row['accession_version'] + ' ' + row['title'] + '\n' +
                    '\n'.join(sequence[i:i + 80] for i in range(0, len(sequence), 80)) + '\n').encode())
        with (directory / (STEM + '.manifest.tsv')).open('w', newline='') as handle:
            writer = csv.DictWriter(handle, list(rows[0]), delimiter='\t')
            writer.writeheader()
            writer.writerows(rows)
        provenance = dict(download_date_utc=date, query=QUERY, source='NCBI nuccore RefSeq',
            fetched_records=len(rows), retained_chromosomes=len(retained),
            excluded_records=sum(r['status'] == 'excluded' for r in rows),
            exact_duplicates=sum(r['status'] == 'exact_duplicate' for r in rows),
            curation_date_utc=curation_date or datetime.now(timezone.utc).date().isoformat(),
            policy='Ct chromosomes, NC_/NZ_, >=500 kb, ACGT only; Complete Genome Assembly, latest RefSeq, species taxid 813, no exclusion/anomaly flags; exact original-sequence deduplication',
            esearch_response=search, esummary_response=summary,
            assembly_links_response=links, assembly_summary_response=assembly_summary,
            script_sha256=digest(Path(__file__).read_bytes()),
            files={p.name: digest(p.read_bytes()) for p in directory.iterdir()})
        (directory / (STEM + '.provenance.json')).write_text(json.dumps(provenance, indent=2) + '\n')
        for file in directory.iterdir():
            file.replace(outdir / file.name)
    return provenance


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--outdir', type=Path, default=Path(__file__).resolve().parents[1] / 'assets/reference')
    parser.add_argument('--input-fasta', type=Path)
    parser.add_argument('--summary-json', type=Path)
    parser.add_argument('--search-json', type=Path)
    parser.add_argument('--assembly-links-json', type=Path)
    parser.add_argument('--assembly-summary-json', type=Path)
    parser.add_argument('--download-date', default=datetime.now(timezone.utc).date().isoformat())
    args = parser.parse_args()
    datetime.strptime(args.download_date, '%Y-%m-%d')
    if args.input_fasta:
        if not all([args.summary_json, args.search_json, args.assembly_links_json, args.assembly_summary_json]):
            parser.error('--input-fasta requires --summary-json, --search-json, --assembly-links-json and --assembly-summary-json')
        opener = gzip.open if args.input_fasta.suffix == '.gz' else open
        with opener(args.input_fasta, 'rt') as handle:
            text = handle.read()
        summary = json.loads(args.summary_json.read_text())
        search = json.loads(args.search_json.read_text())
        links = json.loads(args.assembly_links_json.read_text())
        assembly_summary = json.loads(args.assembly_summary_json.read_text())
    else:
        search = json.loads(request('esearch.fcgi', db='nuccore', term=QUERY, retmax=10000, retmode='json'))
        ids = search['esearchresult']['idlist']
        if not ids or len(ids) != int(search['esearchresult']['count']):
            raise ValueError('Empty or truncated search')
        summary = {'result': {'uids': []}}
        parts = []
        for start in range(0, len(ids), 25):
            batch = ','.join(ids[start:start + 25])
            current = json.loads(request('esummary.fcgi', db='nuccore', id=batch, retmode='json'))['result']
            summary['result']['uids'].extend(current['uids'])
            summary['result'].update({uid: current[uid] for uid in current['uids']})
            parts.append(request('efetch.fcgi', db='nuccore', id=batch, rettype='fasta', retmode='text').decode())
        text = ''.join(parts)
        # Repeated id parameters preserve one-to-one Nuccore/Assembly links.
        links = {'linksets': []}
        for start in range(0, len(ids), 25):
            current = fetch_assembly_links(ids[start:start + 25])
            links['linksets'].extend(current['linksets'])
        assembly_ids = sorted({str(value) for link in links['linksets']
            for item in link.get('linksetdbs', []) if item['dbto'] == 'assembly' for value in item['links']})
        assembly_summary = {'result': {'uids': []}}
        for start in range(0, len(assembly_ids), 25):
            current = json.loads(request('esummary.fcgi', db='assembly',
                id=','.join(assembly_ids[start:start + 25]), retmode='json'))['result']
            assembly_summary['result']['uids'].extend(current['uids'])
            assembly_summary['result'].update({uid: current[uid] for uid in current['uids']})
    result = curate(text, summary, search, args.outdir, args.download_date, links, assembly_summary)
    print(f"Retained {result['retained_chromosomes']} chromosomes from {result['fetched_records']} records; "
          f"excluded {result['excluded_records']}; exact duplicates {result['exact_duplicates']}")


if __name__ == '__main__':
    main()
