# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.
#
# Copyright © 2026 BrayanHernandez012

"""Unit tests for RNA sequence analysis and validation.

The tests cover nucleotide counts, sequence totals, base composition,
percentages, complements and invalid-sequence detection, including IUPAC
ambiguity codes.
"""

import sys
import unittest
import core.dna
import core.rna


# Show the help text and exit if -h or --help is the only argument.
if sys.argv[1:] in (['-h'], ['--help']):
    print(__doc__)
    sys.exit(0)

class TestRna(unittest.TestCase):
    """Test RNA sequence analysis and validation helpers."""

    def test_count_rna_nucleotides(self):
        """Check counts of RNA bases, IUPAC codes and total sequence length."""
        # Check that each base and ambiguity code appears in its documented position in the returned tuple.
        self.assertEqual(core.rna.count_nucleotides(
        'CASGUACAUAAACCUCAWACCRAAGGAGUAURAAUACCAAUAGACCAAUGGCGGUGUAGUDGUAAUAGNA'),
        (26, 13, 13, 12, 2, 0, 1, 1, 0, 0, 0, 1, 0, 0, 1, 70))
        self.assertEqual(core.rna.count_nucleotides(
        'AACGMMAAAAKAGKAVUUVAAUAGADAGBAGAAAAAYAAAGGUUUACAUHCCAUACCAAGCACAGACU'),
        (31, 9, 9, 9, 0, 1, 0, 0, 2, 2, 1, 1, 1, 2, 0, 68, ))
        self.assertEqual(core.rna.count_nucleotides(
        'GAGUUAAGCGCCGCGUAAAGUAGUCGCUAUGACUAGUUGGAGUCUGAACGUUAAAACGUUUGAAAAAAGGGCAUU'),
        (24, 19, 21, 11, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 75))

    def test_count_rna_sequence(self):
        """Check the shared known and ambiguous base-count helper with RNA counts."""
        # The shared helper is base-agnostic: its second count represents T for DNA and U for RNA.
        self.assertEqual(core.dna.count_sequence(26, 13, 13, 12, 70),
        (64, 6, 91.42857142857143, 8.571428571428571))
        self.assertEqual(core.dna.count_sequence(31, 9, 9, 9, 68),
        (58, 10, 85.29411764705883, 14.705882352941178))
        self.assertEqual(core.dna.count_sequence(24, 19, 21, 11, 75),
        (75, 0, 100.0, 0.0))

    def test_calculate_rna_base_composition(self):
        """Check the shared AT/GC composition calculation with RNA counts."""
        # Cover W/S ambiguity codes and zero results when there are no known bases.
        self.assertEqual(core.dna.calculate_base_composition(26, 13, 1, 13, 12, 1, 64),
        (60.60606060606061, 39.39393939393939))
        self.assertEqual(core.dna.calculate_base_composition(26, 13, 1, 13, 12, 1, 0),
        (0.0, 0.0))
        self.assertEqual(core.dna.calculate_base_composition(31, 9, 0, 9, 9, 0, 58),
        (68.96551724137932, 31.03448275862069))
        self.assertEqual(core.dna.calculate_base_composition(31, 9, 0, 9, 9, 0, 0),
        (0.0, 0.0))
        self.assertEqual(core.dna.calculate_base_composition(19, 24, 0, 11, 21, 0, 75),
        (57.333333333333336, 42.66666666666667))
        self.assertEqual(core.dna.calculate_base_composition(19, 24, 0, 11, 21, 0, 0),
        (0.0, 0.0))

    def test_calculate_rna_nucleotides_percentages(self):
        """Check A, U, G and C percentages using the helper shared with DNA."""
        # U occupies the second position, which represents T when the helper is used for DNA.
        self.assertEqual(core.dna.calculate_nucleotide_percentages(26, 13, 13, 12, 64),
        (40.625, 20.3125, 20.3125, 18.75))
        self.assertEqual(core.dna.calculate_nucleotide_percentages(26, 13, 13, 12, 0),
        (0.0, 0.0, 0.0, 0.0))
        self.assertEqual(core.dna.calculate_nucleotide_percentages(31, 9, 9, 9, 58),
        (53.44827586206896, 15.517241379310345, 15.517241379310345, 15.517241379310345))
        self.assertEqual(core.dna.calculate_nucleotide_percentages(31, 9, 9, 9, 0),
        (0.0, 0.0, 0.0, 0.0))
        self.assertEqual(core.dna.calculate_nucleotide_percentages(24, 19, 21, 11, 75),
        (32.0, 25.333333333333336, 28.000000000000004, 14.666666666666666))
        self.assertEqual(core.dna.calculate_nucleotide_percentages(24, 19, 21, 11, 0),
        (0.0, 0.0, 0.0, 0.0))

    def test_calculate_ambiguous_rna_nucleotide_percentages(self):
        """Check RNA ambiguity-code percentages against the total sequence length."""
        # Cover present and absent codes, as well as a zero-length sequence.
        self.assertEqual(core.dna.calculate_ambiguous_nucleotide_percentages(2, 0, 1, 1, 0, 0, 0, 1, 0, 0, 1, 70),
        (2.857142857142857, 0.0, 1.4285714285714286, 1.4285714285714286, 0.0, 0.0, 0.0, 1.4285714285714286, 0.0, 0.0, 1.4285714285714286))
        self.assertEqual(core.dna.calculate_ambiguous_nucleotide_percentages(0, 2, 1, 1, 0, 0, 0, 0, 1, 0, 1, 0),
        (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0))
        self.assertEqual(core.dna.calculate_ambiguous_nucleotide_percentages(1, 0, 0, 0, 1, 1, 1, 2, 2, 2, 0, 68),
        (1.4705882352941175, 0.0, 0.0, 0.0, 1.4705882352941175, 1.4705882352941175, 1.4705882352941175, 2.941176470588235, 2.941176470588235, 2.941176470588235, 0.0))
        self.assertEqual(core.dna.calculate_ambiguous_nucleotide_percentages(1, 0, 0, 0, 1, 1, 1, 2, 2, 2, 0, 0),
        (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0))
        self.assertEqual(core.dna.calculate_ambiguous_nucleotide_percentages(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 75),
        (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0))
        self.assertEqual(core.dna.calculate_ambiguous_nucleotide_percentages(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
        (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0))

    def test_get_rna_complement(self):
        """Check the complements of RNA bases and ambiguity codes."""
        # A pairs with U; the IUPAC ambiguity codes are checked as well.
        self.assertEqual(core.rna.get_complement(
        'CASGUACAUAAACCUCAWACCRAAGGAGUAURAAUACCAAUAGACCAAUGGCGGUGUAGUDGUAAUAGNA'),
        'GUSCAUGUAUUUGGAGUWUGGYUUCCUCAUAYUUAUGGUUAUCUGGUUACCGCCACAUCAHCAUUAUCNU')
        self.assertEqual(core.rna.get_complement(
        'AACGMMAAAAKAGKAVUUVAAUAGADAGBAGAAAAAYAAAGGUUUACAUHCCAUACCAAGCACAGACU'),
        'UUGCKKUUUUMUCMUBAABUUAUCUHUCVUCUUUUURUUUCCAAAUGUADGGUAUGGUUCGUGUCUGA')
        self.assertEqual(core.rna.get_complement(
        'GAGUUAAGCGCCGCGUAAAGUAGUCGCUAUGACUAGUUGGAGUCUGAACGUUAAAACGUUUGAAAAAAGGGCAUU'),
        'CUCAAUUCGCGGCGCAUUUCAUCAGCGAUACUGAUCAACCUCAGACUUGCAAUUUUGCAAACUUUUUUCCCGUAA')

    def test_is_invalid_rna_sequence(self):
        """Check permitted symbols, invalid symbols and markers for a subsequent record."""
        # T and unsupported letters are invalid in RNA; '>' marks a subsequent FASTA record.
        self.assertTrue(core.rna.is_invalid_rna_sequence(
        'CASGUACAUAAACCUCAWACCRAAGGAGUAURAAUACCAAUAGACCAAUGGCGGUGUAGUDGUAAUAGXA'))
        self.assertFalse(core.rna.is_invalid_rna_sequence(
        'CASGUACAUAAACCUCAWACCRAAGGAGUAURAAUACCAAUAGACCAAUGGCGGUGUAGUDGUAAUAGNA'))
        self.assertEqual(core.rna.is_invalid_rna_sequence(
        'CASGUACAU>AACCUCAWACCRAAGGAGUAURAAUACCAAUAGACCAAUGGCGGUGUAGUDGUAAUAGNA'), 'many genes')
        self.assertTrue(core.rna.is_invalid_rna_sequence(
        'AACGMMAAAAKAGKAVUUVAAUAGADAGBAGAAAAAYAAAGGUUUACAUHCCAUACCAAGCACAGACUI'))
        self.assertFalse(core.rna.is_invalid_rna_sequence(
        'AACGMMAAAAKAGKAVUUVAAUAGADAGBAGAAAAAYAAAGGUUUACAUHCCAUACCAAGCACAGACU'))
        self.assertEqual(core.rna.is_invalid_rna_sequence(
        'AACGMMAAAAKA>KAVUUVAAUAGADAGBAGAAAAAYAAAGGUUUACAUHCCAUACCAAGCACAGACU'), 'many genes')
        self.assertTrue(core.rna.is_invalid_rna_sequence(
        'GAGUUAAGCGFCGCGUAAAGUAGUCGCUAUGACUAGUUGGAGUCUGAACGUUAAAACGUUUGAAAAAAGGGCAUU'))
        self.assertFalse(core.rna.is_invalid_rna_sequence(
        'GAGUUAAGCGCCGCGUAAAGUAGUCGCUAUGACUAGUUGGAGUCUGAACGUUAAAACGUUUGAAAAAAGGGCAUU'))
        self.assertEqual(core.rna.is_invalid_rna_sequence(
        'GAGUUAAGCGCCGCGUAAAGUAGUCGCUAUGACUAGUUGGAGUCUGAACGUUAAAACGUUUGAAA>AAGGGCAUU'), 'many genes')




if __name__ == '__main__':
    unittest.main()
