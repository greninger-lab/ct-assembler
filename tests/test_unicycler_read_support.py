import importlib.util
from pathlib import Path
import tempfile
import unittest

spec = importlib.util.spec_from_file_location('audit', Path(__file__).with_name('unicycler_read_support.py'))
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)


class CoordinateTests(unittest.TestCase):
    def paf(self, directory, strand='+', target='hybrid'):
        path = Path(directory)/'alignment.paf'
        path.write_text(f'consensus\t507\t0\t507\t{strand}\t{target}\t507\t0\t507\t506\t508\t60\tcs:Z::500=AC+g=TA-c=GG\n')
        return path

    def test_indels_do_not_shift_pileups_to_adjacent_bases(self):
        with tempfile.TemporaryDirectory() as directory:
            paf = self.paf(directory)
            forward = audit.positions(paf, set(range(501, 508)))
            self.assertEqual({p: v[1] for p,v in forward.items()}, {501:501,502:502,504:503,505:504,506:506,507:507})
            reverse = audit.positions(paf, set(range(501,508)), False)
            self.assertEqual({p: v[1] for p,v in reverse.items()}, {501:501,502:502,503:504,504:505,506:506,507:507})

    def test_reverse_strand_and_ambiguous_placements(self):
        with tempfile.TemporaryDirectory() as directory:
            paf = self.paf(directory, '-')
            mapped = audit.positions(paf, set(range(1,8)))
            self.assertEqual({p: v[1] for p,v in mapped.items()}, {7:501,6:502,4:503,3:504,2:506,1:507})
            self.assertTrue(all(v[2]=='-' for v in mapped.values()))
            paf.write_text(paf.read_text()+paf.read_text().replace('\thybrid\t','\tother\t'))
            self.assertEqual(audit.positions(paf, {1,2,3}), {})


if __name__ == '__main__':
    unittest.main()
