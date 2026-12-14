#!/usr/bin/env python3
"""Build versioned PubMLST snapshots and verify official Bakta light database releases.

Downloads use the public APIs. Snapshot manifests state access restrictions and hashes.
Existing complete snapshots are never overwritten. No database updates occur in a run.
"""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import io
import os
import posixpath
import json
from pathlib import Path
import re
import shutil
import sqlite3
import subprocess
import tarfile
import tempfile

API='https://rest.pubmlst.org/db/pubmlst_chlamydiales_seqdef'
SCHEMES={'chlamydiales':(1,('enoA','fumC','gatA','gidA','hemN','hflX','oppA')),
         'c.trachomatis':(38,('glyA','leuS','lysS','mdhC','pdhA','pykF','yhbG')),
         'plasmid':(40,tuple('CHLAM%04d'%i for i in range(895,903)))}
BAKTA_VERSIONS='https://raw.githubusercontent.com/oschwengers/bakta/main/db-versions.json'
AUTH_HEADER=None
CLA_REVISION='c0f871a99d96' # pyMLST 2.3.2 classical MLST schema, checked against upstream.


def digest(path,algorithm='sha256'):
    h=hashlib.new(algorithm)
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda:stream.read(1024*1024),b''):h.update(chunk)
    return h.hexdigest()


def fetch(url,path,resume=False):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    command=['curl','-fsSL','--retry','3','--connect-timeout','30']
    if AUTH_HEADER is not None and url.startswith(API+'/'):
        command+=['--header','@'+str(AUTH_HEADER),'--max-redirs','0']
    if resume:command+=['-C','-']
    download=path if resume else path.with_name(path.name+'.partial')
    command += [url,'-o',str(download)]
    subprocess.run(command,check=True)
    if not resume:download.replace(path)
    return path


def cached(url,cache,name,sources):
    path=Path(cache)/name
    if not path.exists():fetch(url,path)
    sources.append(dict(url=url,file=name,sha256=digest(path)))
    return path


def alleles(text,gene):
    records={};key=None
    for line in text.splitlines():
        if line.startswith('>'):
            match=re.search(r'(\d+)$',line[1:].split()[0])
            if not match or int(match.group())<1:raise ValueError('Invalid registered allele ID for '+gene)
            key=int(match.group())
            if key in records:raise ValueError('Duplicate registered allele ID')
            records[key]=''
        elif line.strip():
            if key is None:raise ValueError('Sequence before allele header')
            records[key]+=line.strip().upper()
    if not records or any(not seq or set(seq)-set('ACGT') for seq in records.values()):
        raise ValueError('Expected unambiguous registered DNA alleles for '+gene)
    return records


def profiles(text,loci,registered):
    reader=csv.DictReader(io.StringIO(text.lstrip('\ufeff')),delimiter='\t')
    if not {'ST',*loci}<=set(reader.fieldnames or []):raise ValueError('Scheme profile columns do not match loci')
    result={}
    for row in reader:
        st=int(row['ST']);profile={gene:int(row[gene]) for gene in loci}
        if st<1 or st in result or any(a not in registered[g] for g,a in profile.items()):
            raise ValueError('Invalid/duplicate ST or profile references an unavailable registered allele')
        result[st]=profile
    if not result:raise ValueError('No registered profiles')
    return result


def write_database(path,registered,known,scheme_url,description,version):
    with sqlite3.connect(path) as db:
        db.executescript('''
        CREATE TABLE mlst_type (name VARCHAR(4) NOT NULL PRIMARY KEY, source VARCHAR, species VARCHAR, mlst VARCHAR, version VARCHAR);
        CREATE TABLE alembic_version (version_num VARCHAR(32) NOT NULL PRIMARY KEY);
        CREATE TABLE sequences (id INTEGER NOT NULL PRIMARY KEY, sequence TEXT, gene TEXT, allele INTEGER);
        CREATE TABLE mlst (id INTEGER NOT NULL PRIMARY KEY, st INTEGER, gene TEXT, allele INTEGER);
        CREATE UNIQUE INDEX allele_gene ON sequences(gene,allele);
        CREATE UNIQUE INDEX profile_gene ON mlst(st,gene);
        ''')
        db.execute('INSERT INTO alembic_version VALUES (?)',(CLA_REVISION,))
        db.execute('INSERT INTO mlst_type VALUES (?,?,?,?,?)',('cla',scheme_url,'Chlamydiales',description,version))
        db.executemany('INSERT INTO sequences(sequence,gene,allele) VALUES (?,?,?)',
            [(seq,gene,allele) for gene,values in registered.items() for allele,seq in sorted(values.items())])
        db.executemany('INSERT INTO mlst(st,gene,allele) VALUES (?,?,?)',
            [(st,gene,allele) for st,profile in sorted(known.items()) for gene,allele in profile.items()])
        if db.execute('PRAGMA integrity_check').fetchone()[0]!='ok':raise ValueError('SQLite integrity check failed')


def pubmlst(args):
    version=args.snapshot_date+('-authenticated' if AUTH_HEADER is not None else '-public');destination=args.outdir/'pubmlst'/version
    if (destination/'manifest.json').exists():
        print('Using existing PubMLST snapshot:',destination);return destination
    sources=[];schemes=[];cache=args.cache/('pubmlst-'+version)
    destination.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='pubmlst-',dir=destination.parent) as tmp:
        stage=Path(tmp)
        restrictions=[]
        for name,(id,loci) in SCHEMES.items():
            url=API+'/schemes/'+str(id)
            metadata=json.loads(cached(url,cache,name+'.scheme.json',sources).read_text())
            if {u.rsplit('/',1)[-1] for u in metadata['loci']}!=set(loci):raise ValueError('Unexpected PubMLST scheme locus set')
            if metadata.get('message'):restrictions.append(metadata['message'])
            registered={}
            for gene in loci:
                detail=json.loads(cached(API+'/loci/'+gene,cache,gene+'.locus.json',sources).read_text())
                registered[gene]=alleles(cached(detail['alleles_fasta'],cache,gene+'.fasta',sources).read_text(),gene)
            known=profiles(cached(metadata['profiles_csv'],cache,name+'.profiles.tsv',sources).read_text(),loci,registered)
            if AUTH_HEADER is not None and metadata.get('message'):raise ValueError('Authenticated response still has an access restriction')
            if AUTH_HEADER is not None and len(known)!=metadata['records']:raise ValueError('Authenticated profile count differs from scheme metadata')
            version_label=args.snapshot_date+('; authenticated API snapshot' if AUTH_HEADER is not None else '; public API snapshot')
            write_database(stage/name,registered,known,url,metadata['description'],version_label)
            schemes.append(dict(name=name,scheme_id=id,url=url,description=metadata['description'],
                last_updated=metadata.get('last_updated',''),loci=list(loci),alleles={g:len(v) for g,v in registered.items()},
                profiles=len(known),database_sha256=digest(stage/name),access_message=metadata.get('message','')))
        manifest=dict(snapshot_date=args.snapshot_date,access='authenticated_api_key' if AUTH_HEADER is not None else 'public_unauthenticated',access_restrictions=sorted(set(restrictions)),
            downloaded_at_utc=datetime.now(timezone.utc).isoformat(),schema='pyMLST 2.3.2 classical MLST',alembic_revision=CLA_REVISION,
            schemes=schemes,sources=sources)
        (stage/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
        if destination.exists():raise ValueError('Refusing to replace an incomplete/existing versioned snapshot: '+str(destination))
        stage.rename(destination)
    print('Built PubMLST snapshot:',destination)
    return destination


def safe_extract(archive,target):
    with tarfile.open(archive,'r:xz') as tar:
        members=tar.getmembers()
        for member in members:
            p=Path(member.name)
            if p.is_absolute() or '..' in p.parts or not (member.isfile() or member.isdir() or member.issym() or member.islnk()):
                raise ValueError('Unsafe member in Bakta archive')
            if member.issym() or member.islnk():
                link=member.linkname
                linked=posixpath.normpath(posixpath.join(posixpath.dirname(member.name),link) if member.issym() else link)
                if link.startswith('/') or linked=='..' or linked.startswith('../'):
                    raise ValueError('Archive link escapes extraction directory')
        tar.extractall(target,members=members)


def bakta(args):
    versions=json.loads(fetch(BAKTA_VERSIONS,args.cache/'bakta-db-versions.json').read_text())
    compatible=[r for r in versions if r['major']==6]
    if not compatible:raise ValueError('No database compatible with Bakta 1.12.2')
    release=max(compatible,key=lambda r:r['minor']);version='%s.%s'%(release['major'],release['minor'])
    destination=args.outdir/'bakta'/(version+'-light')
    if (destination/'manifest.json').exists():print('Using existing Bakta release:',destination);return destination
    url='https://zenodo.org/api/records/%s/files/db-light.tar.xz/content'%release['record']
    archive=args.cache/('db-light-'+version+'.tar.xz')
    if not archive.exists() or digest(archive,'md5')!=release['md5-light']:fetch(url,archive,resume=True)
    if digest(archive,'md5')!=release['md5-light']:raise ValueError('Bakta archive checksum mismatch')
    destination.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='bakta-',dir=destination.parent) as tmp:
        stage=Path(tmp);safe_extract(archive,stage)
        db=stage/'db-light';info=json.loads((db/'version.json').read_text())
        if info['major']!=6 or info['minor']!=release['minor'] or not (db/'bakta.db').is_file():raise ValueError('Bakta database version/layout mismatch')
        # Match bakta_db's required post-install AMRFinderPlus update.
        subprocess.run(['docker','run','--rm','-v',str(stage)+':/data',args.bakta_container,
            'amrfinder_update','--force_update','--database','/data/db-light/amrfinderplus-db'],check=True)
        amr=db/'amrfinderplus-db/latest/version.txt'
        if not amr.is_file():raise ValueError('AMRFinderPlus database installation incomplete')
        manifest=dict(amrfinderplus_database_version=amr.read_text().strip(),bakta_software='1.12.2',database_version=version,type='light',release=release,
            archive_url=url,archive_md5=digest(archive,'md5'),archive_sha256=digest(archive),database_version_info=info,
            snapshot_date=args.snapshot_date)
        (stage/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
        if destination.exists():raise ValueError('Refusing to replace existing versioned Bakta release')
        stage.rename(destination)
    print('Verified Bakta light database:',destination)
    return destination


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--outdir',type=Path,required=True)
    p.add_argument('--cache',type=Path,required=True)
    p.add_argument('--pubmlst-api-key-file',type=Path,help='Local file containing only the API key; never copied into a snapshot')
    p.add_argument('--bakta-container',default='quay.io/biocontainers/bakta:1.12.2--pyhdfd78af_0')
    p.add_argument('--kind',choices=['pubmlst','bakta','all'],default='all')
    p.add_argument('--snapshot-date',default=datetime.now(timezone.utc).date().isoformat())
    args=p.parse_args()
    if not re.fullmatch(r'\d{4}-\d{2}-\d{2}',args.snapshot_date):p.error('Expected YYYY-MM-DD snapshot date')
    args.outdir=args.outdir.resolve();args.cache=args.cache.resolve();args.cache.mkdir(parents=True,exist_ok=True)
    global AUTH_HEADER
    header=None
    try:
        if args.pubmlst_api_key_file:
            key=args.pubmlst_api_key_file.read_text().strip()
            if not key or '\n' in key or '\r' in key:raise ValueError('Expected a single API key in the local key file')
            with tempfile.NamedTemporaryFile(mode='w',prefix='pubmlst-auth-',dir=args.cache,delete=False) as out:
                os.chmod(out.name,0o600);out.write('X-API-Key: '+key+'\n');header=Path(out.name)
            AUTH_HEADER=header
        if args.kind in ['pubmlst','all']:pubmlst(args)
        if args.kind in ['bakta','all']:bakta(args)
    finally:
        AUTH_HEADER=None
        if header is not None:header.unlink(missing_ok=True)


if __name__=='__main__':main()
