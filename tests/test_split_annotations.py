import importlib.util
import json
from pathlib import Path
import subprocess
import tempfile
import unittest

spec = importlib.util.spec_from_file_location('split_annotations', Path(__file__).parents[1] / 'bin/split_annotations.py')
helper = importlib.util.module_from_spec(spec)
spec.loader.exec_module(helper)


def fixture(root, sample, plasmids=1, chromosome_reads=True):
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    records = {sample: 'ACGT' * 25}
    for index in range(plasmids):
        name = sample + '_plasmid' + ('_' + str(index + 1) if plasmids > 1 else '')
        records[name] = 'TGCA' * 20
    prefix = root / sample
    fasta = prefix.with_suffix('.fna')
    genbank = prefix.with_suffix('.gbff')
    gff = prefix.with_suffix('.gff3')
    fasta.write_text(''.join('>' + name + '\n' + sequence + '\n' for name, sequence in records.items()))
    genbank.write_text(''.join(f'LOCUS       {name} {len(sequence)} bp DNA\nVERSION     {name}\nFEATURES             Location/Qualifiers\n     gene            1..10\n                     /gene="gene_{index}"\nORIGIN\n        1 {sequence.lower()}\n//\n' for index, (name, sequence) in enumerate(records.items())))
    gff.write_text('##gff-version 3\n' + ''.join(f'##sequence-region {name} 1 {len(sequence)}\n{name}\tBakta\tgene\t1\t10\t.\t+\t.\tID=gene_{index}\n' for index, (name, sequence) in enumerate(records.items())) + '##FASTA\n' + fasta.read_text())
    sam = prefix.with_suffix('.sam')
    header = '@HD\tVN:1.6\tSO:coordinate\n' + ''.join(f'@SQ\tSN:{name}\tLN:{len(sequence)}\n' for name, sequence in records.items())
    reads = []
    if chromosome_reads:
        reads.append(f'chr_read\t0\t{sample}\t1\t42\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tNM:i:0\n')
        if plasmids:
            mate = list(records)[1]
            reads.append(f'cross_mate\t65\t{sample}\t20\t30\t10M\t{mate}\t1\t0\tACGTACGTAC\tIIIIIIIIII\tMC:Z:10M\n')
    for name in list(records)[1:]:
        reads.append(f'{name}_read\t0\t{name}\t1\t37\t10M\t*\t0\t0\tTGCATGCATG\tIIIIIIIIII\tNM:i:0\n')
    sam.write_text(header + ''.join(reads))
    bam = prefix.with_suffix('.bam')
    subprocess.run(['samtools', 'view', '-b', '-o', str(bam), str(sam)], check=True, capture_output=True)
    subprocess.run(['samtools', 'index', str(bam)], check=True)
    return fasta, gff, genbank, bam, records


class SplitAnnotationTests(unittest.TestCase):
    def check_export(self, sample, plasmids, chromosome_reads=True):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            fasta, gff, gb, bam, records = fixture(root, sample, plasmids, chromosome_reads)
            out = root / 'exports'
            helper.export(sample, fasta, gff, gb, bam, out)
            for identifier, sequence in records.items():
                role, prefix = helper.replicon(sample, identifier)
                folder = out / role
                self.assertEqual(helper.fasta_records(folder / (prefix + '.fna')), {identifier: sequence})
                self.assertEqual(helper.genbank_records(folder / (prefix + '.gbff'))[identifier], helper.genbank_records(gb)[identifier])
                gff_text = (folder / (prefix + '.gff3')).read_text()
                features = [line.split('\t')[0] for line in gff_text.split('##FASTA')[0].splitlines() if line and not line.startswith('#')]
                self.assertEqual(features, [identifier])
                self.assertIn('>' + identifier + '\n' + sequence, gff_text)
                target = folder / (prefix + '.annotation.bam')
                header = subprocess.check_output(['samtools', 'view', '-H', str(target)], text=True)
                sq = [line for line in header.splitlines() if line.startswith('@SQ\t')]
                self.assertEqual(len(sq), 1)
                self.assertIn('SN:' + identifier + '\tLN:' + str(len(sequence)), sq[0])
                original = subprocess.check_output(['samtools', 'view', str(bam), identifier], text=True).splitlines()
                exported = subprocess.check_output(['samtools', 'view', str(target), identifier], text=True).splitlines()
                self.assertEqual([line.split('\t')[0] for line in exported], [line.split('\t')[0] for line in original])
                for first, second in zip(original, exported):
                    self.assertEqual(first.split('\t')[2:6], second.split('\t')[2:6])
                self.assertTrue(Path(str(target) + '.bai').is_file())
                for line in exported:
                    fields = line.split('\t')
                    self.assertIn(fields[6], ['*', '=', identifier])
                    if fields[0] == 'cross_mate':
                        self.assertEqual(fields[6:9], ['*', '0', '0'])
                        self.assertTrue(int(fields[1]) & 8)
                        self.assertNotIn('MC:Z:10M', fields)
            manifest = json.loads((out / (sample + '.annotation_exports.json')).read_text())
            self.assertEqual(len(manifest['replicons']), len(records))
            self.assertEqual(sum(item['external_mate_links_removed'] for item in manifest['replicons']), int(plasmids > 0 and chromosome_reads))
            self.assertEqual((out / 'plasmid').exists(), plasmids > 0)
            return

    def test_chromosome_and_plasmid_preserve_annotations_and_joint_alignments(self):
        self.check_export('sample', 1)

    def test_chromosome_only_with_zero_mapped_reads(self):
        self.check_export('negative', 0, False)

    def test_multiple_plasmids_and_sample_name_ending_in_plasmid(self):
        self.check_export('sample_plasmid', 2)

    def test_unexpected_sequence_name_is_rejected(self):
        with self.assertRaises(ValueError):
            helper.replicon('sample', 'another_sample')


if __name__ == '__main__':
    unittest.main()
