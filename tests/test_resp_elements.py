"""Regression tests for RESP element recognition."""

import unittest

from modules.resp_workflow import _guess_element


class RespElementTests(unittest.TestCase):

    def test_element_recognition(self):
        cases = [
            ("N",   "N.am",  "N"),
            ("N1",  "N.pl3", "N"),
            ("N2",  "N.3",   "N"),
            ("CA",  "C.3",   "C"),
            ("C1",  "C.ar",  "C"),
            ("C2",  "C.2",   "C"),
            ("O1",  "O.co2", "O"),
            ("O2",  "O.2",   "O"),
            ("S1",  "S.3",   "S"),
            ("H1",  "H",     "H"),
            ("CL1", "Cl",    "Cl"),
            ("BR1", "Br",    "Br"),
            ("NA1", "Na",    "Na"),
            ("CA1", "Ca",    "Ca"),
            ("I1",  "I",     "I"),
        ]

        for name, atom_type, expected in cases:
            with self.subTest(name=name, atom_type=atom_type):
                self.assertEqual(
                    _guess_element(name, atom_type),
                    expected
                )


if __name__ == "__main__":
    unittest.main()
