#!/usr/bin/env python3
"""Build accession-backed full-CDS ompA references from reviewed label assignments."""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import io
import json
from pathlib import Path
import re
import tempfile
from Bio import SeqIO
from Bio.SeqFeature import ExactPosition
from update_plasmid_panel import request


def sha(value):
    return hashlib.sha256(value).hexdigest()


def curate(curation, records, outdir, date):
    rows, sequences, quarantined = [], {}, {}
    for entry in curation:
        accession = entry['accession_version']
        if accession not in records:
            raise ValueError('Missing accession-version record: '+accession)
        record=records[accession]
        source=next((f.qualifiers for f in record.features if f.type=='source'),{})
        organism=' '.join(source.get('organism',[]))
        if not organism.startswith('Chlamydia trachomatis'):
            raise ValueError('Reference is not C. trachomatis: '+accession)
        evidence=' '.join([record.description]+sum([source.get(k,[]) for k in ['strain','isolate','serotype','serovar']],[]))
        label=entry['variant_label']
        if entry['genovar']!=label and (accession,label,entry['genovar'])!=('CP002024.1','L2c','L2') and not (entry.get('genovar_evidence_url','').startswith('https://') and entry.get('label_basis','').strip()):
            raise ValueError('Unreviewed mapping between genovar and reference variant: '+accession)
        reviewed_override=(entry.get('genovar_evidence_url','').startswith('https://') and entry.get('label_basis','').strip() and entry.get('genovar_evidence_sequence_sha256',''))
        if not re.search(r'\b'+re.escape(label)+r'(?=[/\s,\-]|$)',evidence) and not reviewed_override:
            raise ValueError('Reviewed label is absent from record metadata: '+accession+' '+label)
        cds=[f for f in record.features if f.type=='CDS']
        if entry['cds_start_0based']:
            cds=[f for f in cds if int(f.location.start)==int(entry['cds_start_0based'])]
        else:
            cds=[f for f in cds if any(g.lower() in ['ompa','omp1'] for g in f.qualifiers.get('gene',[]))]
            if not cds and accession=='M33636.1':cds=[f for f in record.features if f.type=='CDS']
        if len(cds)!=1:
            raise ValueError('Expected one reviewed ompA CDS: '+accession)
        feature=cds[0]
        if any(not isinstance(x,ExactPosition) for x in [feature.location.start,feature.location.end]) or feature.qualifiers.get('codon_start',['1'])!=['1'] or feature.qualifiers.get('pseudo') is not None:
            raise ValueError('Partial/pseudo CDS is not an anchor: '+accession)
        sequence=str(feature.extract(record.seq)).upper()
        protein=str(feature.extract(record.seq).translate(table=11))
        if entry.get('genovar_evidence_sequence_sha256') and sha(sequence.encode())!=entry['genovar_evidence_sequence_sha256']:
            raise ValueError('Reviewed genovar-label evidence sequence checksum mismatch: '+accession)
        if not 900<=len(sequence)<=1500 or set(sequence)-set('ACGT') or len(sequence)%3 or sequence[:3]!='ATG' or not protein.endswith('*') or '*' in protein[:-1]:
            raise ValueError('Expected a complete unambiguous ompA ORF: '+accession)
        identifier=entry['genovar']+'_'+accession
        status=entry.get('status','approved')
        if status not in ['approved','quarantined']:raise ValueError('Unknown reference curation status')
        (quarantined if status=='quarantined' else sequences)[identifier]=sequence
        rows.append(dict(allele_id=identifier,genovar=entry['genovar'],variant_label=label,
            accession_version=accession,status=status,quarantine_reason=entry.get('quarantine_reason',''),length=len(sequence),sequence_sha256=sha(sequence.encode()),
            cds_start_0based=int(feature.location.start),cds_end=int(feature.location.end),strand=feature.location.strand,
            record_title=record.description,record_label_evidence=evidence,label_basis=entry['label_basis'],genovar_evidence_url=entry.get('genovar_evidence_url',''),genovar_evidence_sequence_sha256=entry.get('genovar_evidence_sequence_sha256',''),
            source_url=entry['source_url'],download_date_utc=date))
    groups={}
    for row in rows:
        if row['status']=='approved':groups.setdefault(row['sequence_sha256'],set()).add(row['genovar'])
    outdir=Path(outdir);outdir.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=outdir) as temporary:
        root=Path(temporary)
        (root/'ompa_references.fasta').write_text(''.join('>'+id+'\n'+seq+'\n' for id,seq in sequences.items()))
        (root/'ompa_quarantined.fasta').write_text(''.join('>'+id+'\n'+seq+'\n' for id,seq in quarantined.items()))
        with (root/'ompa_manifest.tsv').open('w',newline='') as h:
            writer=csv.DictWriter(h,fieldnames=list(rows[0]),delimiter='\t');writer.writeheader();writer.writerows(rows)
        provenance=dict(database_version=date,source='Reviewed NCBI GenBank accession-version records',
            reference_records=len(sequences),reviewed_records=len(rows),quarantined_records=len(quarantined),unique_sequences=len(groups),genovars=sorted({r['genovar'] for r in rows if r['status']=='approved'}),
            cross_genovar_identical_sequences=[sorted(v) for v in groups.values() if len(v)>1],
            curation_sha256=sha(json.dumps(curation,sort_keys=True).encode()),
            policy='Reviewed labels and CDS boundaries; complete unambiguous ORFs; aliases retained. L2c is a reference variant within L2, not a separately asserted ompA serovar. No inferred labels from this pipeline are admitted.',
            files={p.name:sha(p.read_bytes()) for p in root.iterdir()})
        (root/'ompa_provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
        for file in root.iterdir():file.replace(outdir/file.name)
    return provenance


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    root=Path(__file__).resolve().parents[1]
    parser.add_argument('--curation',type=Path,default=root/'assets/typing/ompa_curation.tsv')
    parser.add_argument('--records',type=Path,nargs='+',help='Local GenBank files for offline curation')
    parser.add_argument('--outdir',type=Path,default=root/'assets/typing')
    parser.add_argument('--download-date',default=datetime.now(timezone.utc).date().isoformat())
    args=parser.parse_args()
    with args.curation.open() as h:curation=list(csv.DictReader(h,delimiter='\t'))
    records={}
    if args.records:
        for file in args.records:
            for record in SeqIO.parse(file,'genbank'):records[record.id]=record
    else:
        accessions=[r['accession_version'] for r in curation]
        for start in range(0,len(accessions),10):
            text=request('efetch.fcgi',db='nuccore',id=','.join(accessions[start:start+10]),rettype='gb',retmode='text').decode()
            for record in SeqIO.parse(io.StringIO(text),'genbank'):records[record.id]=record
    print(json.dumps(curate(curation,records,args.outdir,args.download_date),indent=2))


if __name__=='__main__':main()
