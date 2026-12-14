#!/usr/bin/env python3
"""Validate claMLST output against complete registered profiles and record provenance."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sqlite3


def summarize(path,database,loci):
    with Path(path).open() as stream:rows=list(csv.DictReader(stream,delimiter='\t'))
    dbpath=Path(database)
    with sqlite3.connect(dbpath.resolve().as_uri()+'?mode=ro',uri=True) as db:
        registered={}
        for st,gene,allele in db.execute('SELECT st,gene,allele FROM mlst'):registered.setdefault(st,{})[gene]=allele
        genes={r[0] for r in db.execute('SELECT DISTINCT gene FROM sequences')}
        if genes!=set(loci):raise ValueError('Wrong MLST locus set')
        db.row_factory=sqlite3.Row;meta=db.execute("SELECT * FROM mlst_type WHERE name='cla'").fetchone();metadata=dict(meta) if meta else {}
    if not rows:status='NO_LOCI';st='';profile={}
    else:
        profiles=[];partial=novel=ambiguous=False
        for row in rows:
            profile={}
            for gene in loci:
                value=row.get(gene,'')
                if value.lower()=='new':novel=True
                elif not value:partial=True
                elif not value.isdigit() or int(value)<1:ambiguous=True
                else:profile[gene]=int(value)
            profiles.append(profile)
        unique={tuple(sorted(p.items())) for p in profiles}
        st='';profile=profiles[0]
        if ambiguous or len(unique)>1:status='AMBIGUOUS_PROFILE'
        elif novel:status='NOVEL_ALLELE_CANDIDATE'
        elif partial or len(profile)!=len(loci):status='PARTIAL_PROFILE'
        else:
            matches=sorted(s for s,p in registered.items() if p==profile)
            status='ASSIGNED' if len(matches)==1 else 'UNREGISTERED_PROFILE' if not matches else 'AMBIGUOUS_PROFILE'
            if len(matches)==1:st='ST'+str(matches[0])
    h=hashlib.sha256(dbpath.read_bytes()).hexdigest()
    return dict(status=status,st=st,profile=profile,database_sha256=h,database_metadata=metadata)


def main():
    p=argparse.ArgumentParser();p.add_argument('--sample',required=True);p.add_argument('--ct',required=True);p.add_argument('--chlamydiales',required=True);p.add_argument('--database',required=True);a=p.parse_args()
    ct=summarize(a.ct,Path(a.database)/'c.trachomatis','glyA leuS lysS mdhC pdhA pykF yhbG'.split());generic=summarize(a.chlamydiales,Path(a.database)/'chlamydiales','enoA fumC gatA gidA hemN hflX oppA'.split())
    summary=dict(sample=a.sample,mlst_st=ct['st'],mlst_status=ct['status'],mlst_chlamydiales_st=generic['st'],mlst_chlamydiales_status=generic['status'],mlst_database_version=ct['database_metadata'].get('version') or '',mlst_database_sha256=ct['database_sha256'],mlst_chlamydiales_database_sha256=generic['database_sha256'])
    Path(a.sample+'.mlst.json').write_text(json.dumps(dict(sample=a.sample,summary=summary,ct=ct,chlamydiales=generic),indent=2)+'\n')


if __name__=='__main__':main()
