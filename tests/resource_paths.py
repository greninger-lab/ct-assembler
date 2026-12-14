#!/usr/bin/env python3
"""Test actual main-workflow database defaults and overrides before file validation."""
import argparse
from pathlib import Path
import os
import subprocess
import tempfile


def main():
    p=argparse.ArgumentParser();p.add_argument('--pipeline',type=Path,default=Path(__file__).resolve().parents[1]);a=p.parse_args()
    with tempfile.TemporaryDirectory(prefix='ct-resource-paths-') as tmp:
        root=Path(tmp)
        cases=[('root',['--resources_base','/test-resources'],['bakta=/test-resources/bakta/6.0-light/db-light','mlst=/test-resources/pubmlst/2026-12-09-authenticated','plasmid=/test-resources/pubmlst/2026-12-09-authenticated/plasmid']),('explicit',['--resources_base','/test-resources','--bakta_db','/custom/bakta','--mlst_db','/custom/mlst'],['bakta=/custom/bakta','mlst=/custom/mlst','plasmid=/custom/mlst/plasmid'])]
        for label,args,expected in cases:
            log=root/(label+'.log');missing=root/'intentionally-absent.fasta'
            cmd=['nextflow','-log',str(log),'run',str(a.pipeline/'main.nf'),'--fasta',str(missing),'--skip_host_removal','--skip_taxon_extraction','-ansi-log','false']+args
            result=subprocess.run(cmd,cwd=root,env=dict(os.environ,NXF_OFFLINE='true'),capture_output=True,text=True)
            assert result.returncode!=0 and str(missing) in result.stdout+result.stderr,(label,result.stdout,result.stderr)
            for value in expected:assert value in log.read_text(),(label,value)
            print('PASS database path resolution:',label)


if __name__=='__main__':main()
