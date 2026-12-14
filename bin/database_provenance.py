#!/usr/bin/env python3
"""Inspect container-mounted databases once per run; record immutable versions and hashes."""
import argparse
import hashlib
import json
from pathlib import Path
import sqlite3

EXPECTED={'chlamydiales':set('enoA fumC gatA gidA hemN hflX oppA'.split()),
          'c.trachomatis':set('glyA leuS lysS mdhC pdhA pykF yhbG'.split()),
          'plasmid':set('CHLAM%04d'%i for i in range(895,903))}


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for part in iter(lambda:stream.read(1024*1024),b''):h.update(part)
    return h.hexdigest()


def inspect_mlst(path,name):
    path=Path(path)
    if not path.is_file():raise ValueError('MLST database is inaccessible inside the container: '+str(path))
    with sqlite3.connect(path.resolve().as_uri()+'?mode=ro',uri=True) as db:
        genes={r[0] for r in db.execute('SELECT DISTINCT gene FROM sequences')}
        if genes!=EXPECTED[name]:raise ValueError('Unexpected locus set in '+str(path))
        if db.execute('PRAGMA integrity_check').fetchone()[0]!='ok':raise ValueError('Corrupt SQLite database')
        db.row_factory=sqlite3.Row;row=db.execute("SELECT * FROM mlst_type WHERE name='cla'").fetchone()
        metadata=dict(row) if row else {}
        count=db.execute('SELECT COUNT(DISTINCT st) FROM mlst').fetchone()[0]
    result=dict(name=name,path=str(path),sha256=sha(path),loci=sorted(genes),profiles=count,metadata=metadata)
    manifest_path=path.parent/'manifest.json'
    if manifest_path.is_file():
        manifest=json.loads(manifest_path.read_text())
        expected=next((r['database_sha256'] for r in manifest['schemes'] if r['name']==name),None)
        if expected!=result['sha256']:raise ValueError('Database differs from its snapshot manifest: '+str(path))
        result.update(snapshot_date=manifest['snapshot_date'],access=manifest['access'],access_restrictions=manifest.get('access_restrictions',[]),manifest_sha256=sha(manifest_path))
    return result


def inspect_bakta(path):
    path=Path(path);version=json.loads((path/'version.json').read_text())
    if version['major']!=6 or not (path/'bakta.db').is_file():raise ValueError('Bakta 1.12.2 requires a complete schema-6 database')
    result=dict(path=str(path),version=version,version_sha256=sha(path/'version.json'))
    manifest_path=path.parent/'manifest.json'
    if manifest_path.is_file():result.update(manifest=json.loads(manifest_path.read_text()),manifest_sha256=sha(manifest_path))
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--bakta');p.add_argument('--mlst-dir');p.add_argument('--plasmid');p.add_argument('--output',default='database_provenance.json');a=p.parse_args()
    result={'databases':[]}
    if a.bakta:result['databases'].append(dict(name='bakta',**inspect_bakta(a.bakta)))
    if a.mlst_dir:
        for name in ['chlamydiales','c.trachomatis']:result['databases'].append(inspect_mlst(Path(a.mlst_dir)/name,name))
    if a.plasmid:result['databases'].append(inspect_mlst(a.plasmid,'plasmid'))
    Path(a.output).write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':main()
