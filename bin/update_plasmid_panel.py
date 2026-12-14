#!/usr/bin/env python3
"""Download complete C. trachomatis plasmids and deduplicate exact circular DNA.

Uses only Python's standard library. NCBI access requires network connectivity.
An archived GBSet XML file can be supplied to rebuild without network access.
"""

import argparse
import csv
from datetime import datetime, timezone
import gzip
import hashlib
import json
from pathlib import Path
import re
import tempfile
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

QUERY = ('txid813[Organism:exp] AND plasmid[Title] AND '
         '("complete sequence"[Title] OR "complete genome"[Title])')
BASE = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'


def digest(data):
    return hashlib.sha256(data).hexdigest()


def minimum_rotation(sequence):
    """Booth's algorithm: lexicographically minimal rotation in linear time."""
    doubled = sequence * 2
    size = len(sequence)
    i, j, offset = 0, 1, 0
    while i < size and j < size and offset < size:
        a, b = doubled[i + offset], doubled[j + offset]
        if a == b:
            offset += 1
            continue
        if a > b:
            i += offset + 1
            if i == j:
                i += 1
        else:
            j += offset + 1
            if i == j:
                j += 1
        offset = 0
    start = min(i, j)
    return doubled[start:start + size]


def circular_key(sequence):
    reverse = sequence.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
    return min(minimum_rotation(sequence), minimum_rotation(reverse))


def request(endpoint, **params):
    url = BASE + endpoint + '?' + urllib.parse.urlencode(dict(tool='ct-assembler', **params))
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=120) as response:
                data = response.read()
            time.sleep(0.4)  # Respect NCBI's limit of three requests/second without a key.
            return data
        except (OSError, TimeoutError):
            if attempt == 3:
                raise
            time.sleep(2 ** attempt)


def download():
    search = json.loads(request('esearch.fcgi', db='nuccore', term=QUERY,
                                retmode='json', retmax=10000))
    result = search['esearchresult']
    ids = result['idlist']
    if not ids or int(result['count']) != len(ids):
        raise ValueError('Empty or truncated NCBI search; refusing to replace panel')
    root = ET.Element('GBSet')
    for start in range(0, len(ids), 100):
        batch = ids[start:start + 100]
        fetched = ET.fromstring(request('efetch.fcgi', db='nuccore', id=','.join(batch),
                                       rettype='gbwithparts', retmode='xml'))
        records = fetched.findall('GBSeq')
        if len(records) != len(batch):
            raise ValueError('Incomplete NCBI fetch; refusing to replace panel')
        root.extend(records)
    return ET.tostring(root, encoding='utf-8', xml_declaration=True), search


def parse_records(xml):
    root = ET.fromstring(xml)
    if root.tag != 'GBSet' or not root.findall('GBSeq'):
        raise ValueError('Expected a nonempty NCBI GBSet XML response')
    records = []
    seen = set()
    for node in root.findall('GBSeq'):
        value = lambda field: node.findtext('GBSeq_' + field, default='')
        accession = value('accession-version')
        if not re.fullmatch(r'[A-Z][A-Z0-9_]*\.\d+', accession) or accession in seen:
            raise ValueError('Invalid or duplicate accession-version: ' + accession)
        seen.add(accession)
        source = {}
        for feature in node.findall('./GBSeq_feature-table/GBFeature'):
            if feature.findtext('GBFeature_key') == 'source':
                for qualifier in feature.findall('./GBFeature_quals/GBQualifier'):
                    source.setdefault(qualifier.findtext('GBQualifier_name'), []).append(
                        qualifier.findtext('GBQualifier_value', default=''))
        sequence = value('sequence').upper()
        if len(sequence) != int(value('length')):
            raise ValueError('Missing or truncated sequence: ' + accession)
        definition = value('definition')
        reason = ''
        # Historical strains have their own descendant taxids. ESearch uses
        # Organism:exp, so validate the organism name rather than requiring 813.
        if not re.match(r'^Chlamydia trachomatis(?:$|\s)', value('organism')):
            reason = 'not_C_trachomatis'
        elif 'plasmid' not in definition.lower() or not re.search(
                r'complete (sequence|genome)', definition, re.IGNORECASE):
            reason = 'not_complete_plasmid'
        elif not sequence or set(sequence) - set('ACGT'):
            reason = 'ambiguous_or_non_ACGT_sequence'
        records.append(dict(accession_version=accession, definition=definition,
            organism=value('organism'), topology=value('topology'), length=len(sequence),
            strain=';'.join(source.get('strain', [])), isolate=';'.join(source.get('isolate', [])),
            taxids=';'.join(x.removeprefix('taxon:') for x in source.get('db_xref', []) if x.startswith('taxon:')),
            plasmid=';'.join(source.get('plasmid', [])), sequence=sequence,
            sequence_sha256=digest(sequence.encode()), exclusion_reason=reason))
    return records


def build(xml, outdir, date, search=None):
    records = parse_records(xml)
    groups = {}
    for record in records:
        if not record['exclusion_reason']:
            key = circular_key(record['sequence'])
            record['circular_sha256'] = digest(key.encode())
            groups.setdefault(key, []).append(record)
    if not groups:
        raise ValueError('No eligible plasmids; refusing to replace panel')
    representatives = []
    for members in groups.values():
        # Prefer RefSeq when available, then sort accession-version for stable selection.
        members.sort(key=lambda r: (not r['accession_version'].startswith(('NC_', 'NZ_')), r['accession_version']))
        representative = members[0]
        representatives.append(representative)
        for member in members:
            member['representative_accession'] = representative['accession_version']
            member['status'] = 'retained' if member is representative else 'exact_circular_duplicate'
    representatives.sort(key=lambda r: r['accession_version'])
    stem = 'ct_plasmids_ncbi_unique'
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=outdir) as tmp:
        directory = Path(tmp)
        fasta = directory / (stem + '.fasta')
        fasta.write_text(''.join('>' + r['accession_version'] + ' ' + r['definition'] + '\n' +
            '\n'.join(r['sequence'][i:i + 80] for i in range(0, r['length'], 80)) + '\n'
            for r in representatives))
        fields = ['download_date_utc', 'accession_version', 'status', 'representative_accession',
                  'exclusion_reason', 'length', 'organism', 'taxids', 'strain', 'isolate', 'plasmid',
                  'topology', 'sequence_sha256', 'circular_sha256', 'definition', 'ncbi_url']
        with (directory / (stem + '.manifest.tsv')).open('w', newline='') as handle:
            writer = csv.DictWriter(handle, fields, delimiter='\t', extrasaction='ignore')
            writer.writeheader()
            for record in sorted(records, key=lambda r: r['accession_version']):
                writer.writerow(dict(record, download_date_utc=date,
                    status=record.get('status', 'excluded'),
                    ncbi_url='https://www.ncbi.nlm.nih.gov/nuccore/' + record['accession_version']))
        archive = directory / (stem + '.source.xml.gz')
        with archive.open('wb') as handle, gzip.GzipFile(fileobj=handle, mode='wb', filename='', mtime=0) as zipped:
            zipped.write(xml)
        provenance = dict(download_date_utc=date, query=QUERY, database='NCBI nuccore',
            fetched_records=len(records), unique_sequences=len(groups),
            excluded_records=sum(bool(r['exclusion_reason']) for r in records),
            duplicate_records=sum(r.get('status') == 'exact_circular_duplicate' for r in records),
            deduplication='Exact circular rotation and reverse complement; no identity clustering',
            representative_rule='Prefer NC_/NZ_ RefSeq, then accession-version lexical order',
            sequence_orientation='Original NCBI sequence and origin retained',
            ambiguous_sequence_policy='Exclude sequences containing bases other than ACGT',
            circularity_policy='Treat complete plasmids as circular, including records annotated linear',
            script_sha256=digest(Path(__file__).read_bytes()),
            files={p.name: digest(p.read_bytes()) for p in sorted(directory.iterdir())})
        if search is not None:
            provenance['esearch_response'] = search
        (directory / (stem + '.provenance.json')).write_text(json.dumps(provenance, indent=2) + '\n')
        for path in directory.iterdir():
            path.replace(outdir / path.name)
    return provenance


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--outdir', type=Path, default=Path(__file__).resolve().parents[1] / 'assets/reference')
    parser.add_argument('--input-xml', type=Path, help='Rebuild from GBSet XML or .xml.gz without downloading')
    parser.add_argument('--search-json', type=Path, help='Optional ESearch response for an offline rebuild')
    parser.add_argument('--download-date', default=datetime.now(timezone.utc).date().isoformat(),
                        help='Original download date (YYYY-MM-DD), especially for offline rebuilds')
    args = parser.parse_args()
    datetime.strptime(args.download_date, '%Y-%m-%d')
    if args.input_xml:
        xml = (gzip.decompress(args.input_xml.read_bytes()) if args.input_xml.suffix == '.gz'
               else args.input_xml.read_bytes())
        search = json.loads(args.search_json.read_text()) if args.search_json else None
    else:
        xml, search = download()
    if search is not None and len(ET.fromstring(xml).findall('GBSeq')) != int(search['esearchresult']['count']):
        raise ValueError('Search/fetch record counts differ')
    result = build(xml, args.outdir, args.download_date, search)
    print(f"Fetched {result['fetched_records']}; retained {result['unique_sequences']}; "
          f"duplicates {result['duplicate_records']}; excluded {result['excluded_records']}")


if __name__ == '__main__':
    main()
