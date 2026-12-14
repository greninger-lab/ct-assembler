import importlib.util
import json
from pathlib import Path
import sqlite3
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[1]
def module(name):
 spec=importlib.util.spec_from_file_location(name,ROOT/'bin'/f'{name}.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
u=module('update_databases');m=module('chromosome_mlst');p=module('database_provenance')

class DatabaseTests(unittest.TestCase):
    def test_reject_unknown_profile_allele(self):
        with self.assertRaisesRegex(ValueError,'unavailable'):u.profiles('ST\ta\n1\t2\n',['a'],{'a':{1:'ACGT'}})
    def test_parse_official_alleles_and_profiles(self):
        self.assertEqual(u.alleles('>glyA_1\nACGT\n>glyA_2\nTGCA\n','glyA'),{1:'ACGT',2:'TGCA'})
        self.assertEqual(u.profiles('ST\tglyA\tcomplex\n12\t2\ta\n',['glyA'],{'glyA':{2:'ACGT'}}),{12:{'glyA':2}})
    def test_reject_ambiguous_registered_sequence(self):
        with self.assertRaisesRegex(ValueError,'unambiguous'):u.alleles('>a_1\nACGN\n','a')
    def test_full_profile_required_even_if_claMLST_reports_ST(self):
        loci=list(u.SCHEMES['c.trachomatis'][1]);registered={g:{1:'ACGT'} for g in loci};profiles={12:{g:1 for g in loci}}
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);db=root/'db';u.write_database(db,registered,profiles,'https://example/schemes/38','MLST (C. trachomatis)','snapshot')
            path=root/'result.tsv'
            def result(values):path.write_text('Sample\tST\t'+'\t'.join(loci)+'\nx\t12\t'+'\t'.join(values)+'\n');return m.summarize(path,db,loci)
            self.assertEqual(result(['1']*7)['st'],'ST12')
            self.assertEqual(result(['1']*6+[''])['status'],'PARTIAL_PROFILE')
            self.assertEqual(result(['1']*6+['new'])['status'],'NOVEL_ALLELE_CANDIDATE')
            self.assertEqual(result(['1']*6+['1,2'])['status'],'AMBIGUOUS_PROFILE')
    def test_database_manifest_mismatch_fails(self):
        loci=u.SCHEMES['c.trachomatis'][1]
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);db=root/'c.trachomatis';u.write_database(db,{g:{1:'ACGT'} for g in loci},{1:{g:1 for g in loci}},'source','scheme','snapshot')
            self.assertEqual(p.inspect_mlst(db,'c.trachomatis')['profiles'],1)
            (root/'manifest.json').write_text(json.dumps(dict(schemes=[dict(name='c.trachomatis',database_sha256='wrong')],snapshot_date='2026-12-09',access='public')))
            with self.assertRaisesRegex(ValueError,'differs'):p.inspect_mlst(db,'c.trachomatis')
    def test_ambiguous_registered_profile_never_assigns(self):
        loci=list(u.SCHEMES['c.trachomatis'][1]);profile={g:1 for g in loci}
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);db=root/'db';u.write_database(db,{g:{1:'ACGT'} for g in loci},{1:profile,2:profile},'source','scheme','snapshot')
            path=root/'result.tsv';path.write_text('Sample\tST\t'+'\t'.join(loci)+'\nx\t1\t'+'\t'.join(['1']*7)+'\n')
            self.assertEqual(m.summarize(path,db,loci)['status'],'AMBIGUOUS_PROFILE')


class CredentialTests(unittest.TestCase):
    def test_key_header_is_used_only_for_pubmlst(self):
        from unittest.mock import patch
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);header=root/'header';header.write_text('X-API-Key: test-only-key\n');u.AUTH_HEADER=header
            commands=[]
            def fake_run(command,**kwargs):commands.append(command);Path(command[command.index('-o')+1]).write_text('test')
            try:
                with patch.object(u.subprocess,'run',side_effect=fake_run):
                    u.fetch(u.API+'/schemes/1',root/'one.json');u.fetch(u.BAKTA_VERSIONS,root/'two.json')
                self.assertIn('--header',commands[0]);self.assertIn('--max-redirs',commands[0]);self.assertNotIn('--header',commands[1])
                self.assertFalse(any('test-only-key' in arg for command in commands for arg in command))
            finally:u.AUTH_HEADER=None


class ArchiveTests(unittest.TestCase):
    def test_internal_link_is_supported_but_escape_is_rejected(self):
        import io,tarfile
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);archive=root/'safe.tar.xz';target=root/'safe';target.mkdir()
            with tarfile.open(archive,'w:xz') as tar:
                file=tarfile.TarInfo('db-light/data');file.size=4;tar.addfile(file,io.BytesIO(b'test'))
                link=tarfile.TarInfo('db-light/alias');link.type=tarfile.SYMTYPE;link.linkname='data';tar.addfile(link)
            u.safe_extract(archive,target);self.assertEqual((target/'db-light/alias').read_text(),'test')
            with tarfile.open(archive,'w:xz') as tar:
                link=tarfile.TarInfo('db-light/alias');link.type=tarfile.SYMTYPE;link.linkname='../../escape';tar.addfile(link)
            with self.assertRaisesRegex(ValueError,'escapes'):u.safe_extract(archive,root/'bad')

if __name__=='__main__':unittest.main()
