"""Regression checks for the protein-first hybrid parameter selection."""
import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from modules import hybrid_parameters as hp


class HybridRegressionTests(unittest.TestCase):
    def generate(self, protein, gaff, impropers=None, nonbon=None):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            p, g, out, report = [root / n for n in ('protein', 'gaff', 'hybrid', 'report.json')]
            p.write_text('Protein fixture\n' + protein + '\n')
            g.write_text('GAFF fixture\n' + gaff + '\n')
            with patch.object(hp, 'load_native_impropers', return_value=impropers or {}), \
                 patch.object(hp, 'load_native_nonbon', return_value=nonbon or {}):
                try:
                    summary = hp.generate_hybrid_frcmod(p, g, out, root/'parm', root/'native', report)
                except RuntimeError:
                    self.assertFalse(out.exists())
                    self.assertGreater(json.loads(report.read_text())['summary']['unresolved_groups'], 0)
                    raise
            self.assertEqual(summary, json.loads(report.read_text())['summary'])
            return hp.read_frcmod(out), summary

    def test_protein_priority(self):
        groups, summary = self.generate('BOND\nC-N 490.0 1.335', 'BOND\nC-N 317.46 1.397')
        self.assertEqual(groups[('BOND', ('C','N'))], ['C-N 490.0 1.335'])
        self.assertEqual(summary['replaced_groups'], 0)

    def test_flagged_fallback(self):
        groups, summary = self.generate('BOND\nC-N 0.0 0.0 ATTN', 'BOND\nN-C 317.46 1.397')
        self.assertEqual(groups[('BOND', ('C','N'))], ['N-C 317.46 1.397'])
        self.assertEqual(summary['replaced_groups'], 1)

    def test_unresolved_fallback(self):
        for fallback in ('BOND\nC-N 0.0 1.397', 'BOND\nC-N 317.46 1.397 ATTN', 'BOND\nC-O 300 1.3'):
            with self.subTest(fallback=fallback), self.assertRaisesRegex(RuntimeError, 'unresolved parameter groups'):
                self.generate('BOND\nC-N 0.0 0.0 ATTN', fallback)

    def test_native_lj_priority(self):
        native = {'CX': dict(rmin=1.908, epsilon=0.1094, atomic_number=6, source='fixture')}
        groups, summary = self.generate('NONBON\nCX 0.0 0.0 ATTN', 'NONBON\nCX 1.9 0.1', nonbon=native)
        self.assertNotIn(('NONBON', ('CX',)), groups)
        self.assertEqual(summary['inherited_native_nonbon'], 1)
        self.assertEqual(summary['replaced_groups'], 0)

    def test_zero_lj_hydrogen(self):
        native = {'H': dict(rmin=0.0, epsilon=0.0, atomic_number=1, source='fixture')}
        groups, summary = self.generate('NONBON\nH 0.0 0.0 ATTN', 'NONBON\nH 1.0 0.1', nonbon=native)
        self.assertNotIn(('NONBON', ('H',)), groups)
        self.assertEqual(summary['inherited_native_nonbon'], 1)

    def check_improper(self, native, expected, retained):
        line = 'C-CT-N-CX 1.1 180.0 2.0 using the default value'
        groups, summary = self.generate('IMPROPER\n'+line, '', impropers=native)
        self.assertEqual(('IMPROPER', ('C','CT','N','CX')) in groups, retained)
        self.assertEqual(summary[expected], 1)
        if retained:
            self.assertEqual(groups[('IMPROPER', ('C','CT','N','CX'))], [line])

    def test_conflicting_improper(self):
        self.check_improper({('X','X','N','CX'): SimpleNamespace(phi_k=10.5, phase=180., per=2.)}, 'removed_native_conflicts', False)

    def test_equivalent_improper(self):
        self.check_improper({('X','X','N','CX'): SimpleNamespace(phi_k=1.1, phase=180., per=2.)}, 'retained_native_equivalent', True)

    def test_unmatched_improper(self):
        self.check_improper({}, 'retained_no_native', True)

    def test_ambiguous_improper(self):
        value = SimpleNamespace(phi_k=10.5, phase=180., per=2.)
        self.check_improper({('X','X','N','CX'): value, ('X','X','N','CT'): value}, 'retained_ambiguous', True)


if __name__ == '__main__':
    unittest.main()
