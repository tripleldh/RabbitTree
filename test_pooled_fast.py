from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from pooled_fasta import run_iqtree_fast


class FastSearchTest(unittest.TestCase):
    def run_mock(self, newick, threads=128, status=0):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            def fake(command, **kwargs):
                prefix = Path(command[command.index('--prefix')+1])
                prefix.with_suffix('.treefile').write_text(newick)
                return SimpleNamespace(returncode=status)
            with patch('pooled_fasta.subprocess.run', side_effect=fake):
                final, metrics = run_iqtree_fast('iqtree3', root/'nt12.fna', root/'B.nwk',
                                                 ['a_b', 'c', 'd', 'e'], root/'fast', threads)
            self.assertEqual(final.read_text(), newick)
            return metrics

    def test_uses_b_start_and_same_alignment(self):
        for threads, expected in [(128, 32), (4, 4)]:
            metrics = self.run_mock('((a_b,c),d,e);', threads=threads)
            cmd = metrics['command']
            self.assertEqual(cmd[cmd.index('-T')+1], str(expected))
            self.assertEqual(Path(cmd[cmd.index('-s')+1]).name, 'nt12.fna')
            self.assertEqual(Path(cmd[cmd.index('-t')+1]).name, 'B.nwk')
            self.assertIn('--keep-ident', cmd)

    def test_incomplete_tree_or_failed_search(self):
        with self.assertRaises(ValueError):
            self.run_mock('(a_b,c,d);')
        with self.assertRaises(RuntimeError):
            self.run_mock('((a_b,c),d,e);', status=1)


if __name__ == '__main__':
    unittest.main()
