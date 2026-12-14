"""Conservative scheme-40 allele/profile calls and database validation."""
import csv
import importlib.util
import json
import os
from pathlib import Path
import sqlite3
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

spec = importlib.util.spec_from_file_location('pmlst', Path(__file__).parents[1] / 'bin/plasmid_mlst.py')
p = importlib.util.module_from_spec(spec)
spec.loader.exec_module(p)


class PlasmidMlstTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        previous = Path.cwd()
        os.chdir(self.tmp.name)
        self.addCleanup(os.chdir, previous)

    def database(self):
        with sqlite3.connect('db') as db:
            db.executescript('CREATE TABLE sequences(gene TEXT, allele INTEGER, sequence TEXT); '
                             'CREATE TABLE mlst(st INTEGER, gene TEXT, allele INTEGER);')
            db.executemany('INSERT INTO sequences VALUES (?,1,?)', [(g, 'ACGT'*30) for g in p.LOCI])
            db.executemany('INSERT INTO mlst VALUES (1,?,1)', [(g,) for g in p.LOCI])
        return Path('db')

    def hit(self, sequence='ACGT'*30, **kwargs):
        return dict(start=10, span=len(sequence), strand='+', sequence=sequence,
                    full=True, score=120, identity=1, aligned_fraction=1, **kwargs)

    def exact_loci(self):
        return [p.call_locus(g, [self.hit()], {1:'ACGT'*30})[0] for g in p.LOCI]

    def test_database_is_read_only_and_hash_recorded(self):
        path = self.database()
        before = path.read_bytes()
        a, profiles, info = p.read_database(path)
        self.assertEqual(path.read_bytes(), before)
        self.assertEqual(info['database_sha256'], p.sha_file(path))
        self.assertEqual(set(a), set(p.LOCI))
        self.assertEqual(profiles[1], dict.fromkeys(p.LOCI, 1))

    def test_wrong_scheme_and_incomplete_profile_are_rejected(self):
        self.database()
        with sqlite3.connect('db') as db:
            db.execute('DELETE FROM mlst WHERE gene=?', (p.LOCI[0],))
        with self.assertRaisesRegex(ValueError, 'exactly eight'):
            p.read_database('db')
        with sqlite3.connect('db') as db:
            db.execute('UPDATE sequences SET gene="ompA" WHERE gene=?', (p.LOCI[0],))
        with self.assertRaisesRegex(ValueError, 'locus set'):
            p.read_database('db')

    def test_exact_unique_profile_is_required(self):
        loci = self.exact_loci()
        profile = dict.fromkeys(p.LOCI, 1)
        self.assertEqual(p.resolve_profile(loci, {7:profile}, 'detected'), ('ASSIGNED','7',[7]))
        self.assertEqual(p.resolve_profile(loci, {7:profile,8:profile}, 'detected')[0], 'AMBIGUOUS_PROFILE')
        self.assertEqual(p.resolve_profile(loci, {7:dict(profile,CHLAM0895=2)}, 'detected')[0], 'UNREGISTERED_PROFILE')
        self.assertEqual(p.resolve_profile(loci, {7:profile}, 'insufficient_evidence')[1], '')

    def test_partial_masked_and_novel_loci_never_assign_st(self):
        for kind in ['PARTIAL_LOCUS','MASKED_LOCUS','NOVEL_ALLELE_CANDIDATE']:
            hit = self.hit()
            if kind == 'PARTIAL_LOCUS': hit['full'] = False
            elif kind == 'MASKED_LOCUS': hit['sequence'] = 'N'+hit['sequence'][1:]
            else: hit['sequence'] = 'T'+hit['sequence'][1:]
            row, sequence = p.call_locus(p.LOCI[0], [hit], {1:'ACGT'*30})
            self.assertEqual(row['status'], kind)
            loci = self.exact_loci(); loci[0] = row
            self.assertEqual(p.resolve_profile(loci,{1:dict.fromkeys(p.LOCI,1)},'detected')[1], '')

    def test_multiple_placements_or_duplicate_registered_sequences_are_ambiguous(self):
        hit = self.hit()
        row,_ = p.call_locus(p.LOCI[0], [hit,dict(hit,start=100)], {1:hit['sequence']})
        self.assertEqual(row['status'], 'AMBIGUOUS_LOCUS')
        row,_ = p.call_locus(p.LOCI[0], [hit,hit], {1:hit['sequence'],2:hit['sequence']})
        self.assertEqual(row['status'], 'AMBIGUOUS_ALLELE')

    def test_longer_near_match_does_not_hide_exact_registered_allele(self):
        exact = self.hit()
        longer = dict(exact, span=129, sequence=exact['sequence']+'TTTAAATGA', score=127)
        row,_=p.call_locus(p.LOCI[0], [longer,exact], {1:exact['sequence'],2:longer['sequence'][:-1]+'C'})
        self.assertEqual((row['status'],row['allele']), ('EXACT_ALLELE','1'))
        row,_=p.call_locus(p.LOCI[0], [longer,exact], {1:exact['sequence'],2:longer['sequence']})
        self.assertEqual(row['status'],'AMBIGUOUS_LOCUS')

    def psl(self, start, strand='+', full=True):
        return '\t'.join(map(str,[4,0,0,0,0,0,0,0,strand,'q',4,0,4 if full else 3,
            'plasmid_target',16,start,start+4,1,'4,','0,',str(start)+',']))+'\n'

    def test_circular_duplicate_placements_and_reverse_strand(self):
        Path('hits').write_text(self.psl(2)+self.psl(10))
        hits=p.parse_psl('hits',{'q':(p.LOCI[0],1,'GTAC')},'ACGTACGT',.95)
        row,_=p.call_locus(p.LOCI[0],hits[p.LOCI[0]],{1:'GTAC'})
        self.assertEqual(row['status'],'EXACT_ALLELE')
        Path('hits').write_text(self.psl(0,'-'))
        hits=p.parse_psl('hits',{'q':(p.LOCI[0],1,'GCTT')},'AAGCACGT',.95)
        row,_=p.call_locus(p.LOCI[0],hits[p.LOCI[0]],{1:'GCTT'})
        self.assertEqual(row['status'],'EXACT_ALLELE')

    def test_subsequence_and_invalid_coordinates_cannot_call_allele(self):
        Path('hits').write_text(self.psl(0,full=False))
        hits=p.parse_psl('hits',{'q':(p.LOCI[0],1,'ACGT')},'ACGTACGT',.95)
        row,_=p.call_locus(p.LOCI[0],hits[p.LOCI[0]],{1:'ACGT'})
        self.assertEqual(row['status'],'PARTIAL_LOCUS')
        Path('hits').write_text(self.psl(15))
        with self.assertRaisesRegex(ValueError,'coordinates'):
            p.parse_psl('hits',{'q':(p.LOCI[0],1,'ACGT')},'ACGTACGT',.95)

    def args(self, detection, sequence='ACGT', sample='sample'):
        Path('report').write_text('sample\tdetection\n'+sample+'\t'+detection+'\n')
        Path('consensus').write_text('>plasmid\n'+sequence+'\n')
        return SimpleNamespace(sample=sample,plasmid_report='report',consensus='consensus',
                               database='missing',min_identity=.95)

    def test_not_detected_and_all_n_do_not_access_database(self):
        for detection,seq,status in [('not_detected','ACGT','NOT_DETECTED'),('detected','NNNN','NO_CALLABLE_SEQUENCE')]:
            with patch.object(p,'read_database',side_effect=AssertionError('DB accessed')):
                p.run(self.args(detection,seq))
            result=json.loads(Path('sample.plasmid.mlst.json').read_text())
            self.assertEqual(result['summary']['plasmid_mlst_status'],status)
            self.assertEqual(result['summary']['plasmid_mlst_st'],'')

    def test_tool_failure_stops_typing(self):
        self.database();args=self.args('detected');args.database='db'
        with patch.object(p.subprocess,'run',side_effect=RuntimeError('BLAT failed')):
            with self.assertRaisesRegex(RuntimeError,'BLAT failed'):
                p.run(args)


if __name__ == '__main__':
    unittest.main()
