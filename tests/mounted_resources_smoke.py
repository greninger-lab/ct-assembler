#!/usr/bin/env python3
"""Check container-only database values using real typing tools and the Bakta test double."""
import argparse
import csv
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--resources', type=Path, required=True, help='Versioned ct-assembler resource directory')
    parser.add_argument('--workdir', type=Path)
    parser.add_argument('--reuse-fixtures', action='store_true', help='Reuse an existing tests/smoke.py input directory')
    args = parser.parse_args()
    pipeline = Path(__file__).resolve().parents[1]
    root = (args.workdir or Path(tempfile.mkdtemp(prefix='ct-mounted-resources-'))).resolve()
    root.mkdir(parents=True, exist_ok=True)
    hidden = '/ct-assembler-test-resources'
    assert not Path(hidden).exists(), 'Test requires a resource path absent on the launcher'
    source = args.resources.resolve()
    mounted = root/'mounted_resources'
    shutil.copytree(source/'pubmlst',mounted/'pubmlst',dirs_exist_ok=True)
    (mounted/'bakta/6.0-light/db-light').mkdir(parents=True,exist_ok=True)
    (mounted/'bakta/6.0-light/db-light/version.json').write_text('{"major":6,"minor":0}')
    (mounted/'bakta/6.0-light/db-light/bakta.db').touch()
    if not args.reuse_fixtures:
        subprocess.run([sys.executable, str(pipeline/'tests/smoke.py'), '--workdir', str(root)], check=True)
    assert (root/'samplesheet.csv').is_file()
    subprocess.run([
        'nextflow','run',str(pipeline),'--input_csv','samplesheet.csv','--fasta','reference.fasta','--assembly_method','reference',
        '--outdir','mounted-results','--max_reads','600','--max_cpus','2','--max_memory','4.GB',
        '--skip_plasmid_detection','--skip_host_removal','--skip_taxon_extraction','--ompa_typing_enabled','false','--resources_base',hidden,'--annotation_min_coverage','50',
        '--ct_typing_min_called_fraction','0.5','--test_resource_mount',str(mounted),
        '-c',str(pipeline/'tests/mounted_resources.config'),'-profile','docker','-ansi-log','false','-resume',
    ],cwd=root,check=True)
    with (root/'mounted-results/reports/ct_assembler_all_samples_summary.csv').open() as handle:
        rows={row['sample']:row for row in csv.DictReader(handle)}
    assert set(rows)=={'paired','single','unmapped'}
    for sample in ['paired','single']:
        assert rows[sample]['annotation_status']=='COMPLETE',rows[sample]
        assert rows[sample]['genotype_status']=='DISABLED',rows[sample]
        assert rows[sample]['ct_typing_status']=='NO_ANI_MATCH',rows[sample]
        assert (root/f'mounted-results/typing/{sample}.ctrachomatis.mlst.tsv').is_file()
    assert rows['unmapped']['annotation_status']=='SKIPPED_LOW_CALLED_FRACTION'
    assert not Path(hidden).exists()
    print(f'PASS: Bakta and versioned MLST accessed only inside containers; genome comparison uses the staged chromosome panel. Outputs: {root}')


if __name__=='__main__':
    main()
