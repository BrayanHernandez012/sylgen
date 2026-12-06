# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.
#
# Copyright © 2026 BrayanHernandez012

"""Unit tests for DNA sequence analysis and validation.

The tests cover nucleotide counts, sequence totals, base composition,
percentages, complements and invalid-sequence detection, including IUPAC
ambiguity codes.
"""

import sys
import unittest
import core.dna


# Show the help text and exit if -h or --help is the only argument.
if sys.argv[1:] in (['-h'], ['--help']):
    print(__doc__)
    sys.exit(0)

class TestDna(unittest.TestCase):
    """Test DNA sequence analysis and validation helpers."""

    def test_count_dna_nucleotides(self):
        """Check counts of bases, IUPAC codes and total sequence length."""
        # The first two sequences contain ambiguity codes; the third contains only canonical bases.
        self.assertEqual(core.dna.count_nucleotides(
        'GTSCATGTATTTGGAGTWTGGYTTCCTCATAYTTATGGTTATCTGGTTACCGCCACATCAHCATTATCNT'),
        (13, 26, 12, 13, 0, 2, 1, 1, 0, 0, 0, 0, 1, 0, 1, 70))
        self.assertEqual(core.dna.count_nucleotides(
        'TTGCKKTTTTMTCMTBAABTTATCTHTCVTCTTTTTRTTTCCAAATGTADGGTATGGTTCGTGTCTGA'),
        (9, 31, 9, 9, 1, 0, 0, 0, 2, 2, 2, 1, 1, 1, 0, 68))
        self.assertEqual(core.dna.count_nucleotides(
        'CTCAATTCGCGGCGCATTTCATCAGCGATACTGATCAACCTCAGACTTGCAATTTTGCAAACTTTTTTCCCGTAA'),
        (19, 24, 11, 21, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 75))

    def test_count_dna_sequence(self):
        """Check known and ambiguous base counts and their percentages."""
        # Each result contains the known and ambiguous counts, followed by their percentages.
        self.assertEqual(core.dna.count_sequence(13, 26, 12, 13, 70),
        (64, 6, 91.42857142857143, 8.571428571428571))
        self.assertEqual(core.dna.count_sequence(9, 31, 9, 9, 68),
        (58, 10, 85.29411764705883, 14.705882352941178))
        self.assertEqual(core.dna.count_sequence(19, 24, 11, 21, 75),
        (75, 0, 100.0, 0.0))

    def test_calculate_dna_base_composition(self):
        """Check AT and GC content, including inputs with no known bases."""
        # W and S contribute to AT and GC, respectively; zero known-base totals yield zeros.
        self.assertEqual(core.dna.calculate_base_composition(13, 26, 1, 12, 13, 1, 64),
        (60.60606060606061, 39.39393939393939))
        self.assertEqual(core.dna.calculate_base_composition(13, 26, 1, 12, 13, 1, 0),
        (0.0, 0.0))
        self.assertEqual(core.dna.calculate_base_composition(9, 31, 0, 9, 9, 0, 58),
        (68.96551724137932, 31.03448275862069))
        self.assertEqual(core.dna.calculate_base_composition(9, 31, 0, 9, 9, 0, 0),
        (0.0, 0.0))
        self.assertEqual(core.dna.calculate_base_composition(19, 24, 0, 11, 21, 0, 75),
        (57.333333333333336, 42.66666666666667))
        self.assertEqual(core.dna.calculate_base_composition(19, 24, 0, 11, 21, 0, 0),
        (0.0, 0.0))

    def test_calculate_dna_nucleotides_percentages(self):
        """Check the individual percentages of A, T, G and C."""
        # Cover non-zero counts and zero known-base totals.
        self.assertEqual(core.dna.calculate_nucleotide_percentages(13, 26, 12, 13, 64),
        (20.3125, 40.625, 18.75, 20.3125))
        self.assertEqual(core.dna.calculate_nucleotide_percentages(13, 26, 12, 13, 0),
        (0.0, 0.0, 0.0, 0.0))
        self.assertEqual(core.dna.calculate_nucleotide_percentages(9, 31, 9, 9, 58),
        (15.517241379310345, 53.44827586206896, 15.517241379310345, 15.517241379310345))
        self.assertEqual(core.dna.calculate_nucleotide_percentages(9, 31, 9, 9, 0),
        (0.0, 0.0, 0.0, 0.0))
        self.assertEqual(core.dna.calculate_nucleotide_percentages(19, 24, 11, 21, 75),
        (25.333333333333336, 32.0, 14.666666666666666, 28.000000000000004))
        self.assertEqual(core.dna.calculate_nucleotide_percentages(19, 24, 11, 21, 0),
        (0.0, 0.0, 0.0, 0.0))

    def test_calculate_ambiguous_dna_nucleotide_percentages(self):
        """Check each ambiguity code's percentage of the total sequence length."""
        # The cases include different ambiguity codes and a total length of zero.
        self.assertEqual(core.dna.calculate_ambiguous_nucleotide_percentages(0, 2, 1, 1, 0, 0, 0, 0, 1, 0, 1, 70),
        (0.0, 2.857142857142857, 1.4285714285714286, 1.4285714285714286, 0.0, 0.0, 0.0, 0.0, 1.4285714285714286, 0.0, 1.4285714285714286))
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

    def test_get_dna_complement(self):
        """Check the complements of canonical bases and IUPAC codes."""
        # The sequences cover complementary pairs and codes that remain unchanged.
        self.assertEqual(core.dna.get_complement(
        'GTSCATGTATTTGGAGTWTGGYTTCCTCATAYTTATGGTTATCTGGTTACCGCCACATCAHCATTATCNT'),
        'CASGTACATAAACCTCAWACCRAAGGAGTATRAATACCAATAGACCAATGGCGGTGTAGTDGTAATAGNA')
        self.assertEqual(core.dna.get_complement(
        'TTGCKKTTTTMTCMTBAABTTATCTHTCVTCTTTTTRTTTCCAAATGTADGGTATGGTTCGTGTCTGA'),
        'AACGMMAAAAKAGKAVTTVAATAGADAGBAGAAAAAYAAAGGTTTACATHCCATACCAAGCACAGACT')
        self.assertEqual(core.dna.get_complement(
        'CTCAATTCGCGGCGCATTTCATCAGCGATACTGATCAACCTCAGACTTGCAATTTTGCAAACTTTTTTCCCGTAA'),
        'GAGTTAAGCGCCGCGTAAAGTAGTCGCTATGACTAGTTGGAGTCTGAACGTTAAAACGTTTGAAAAAAGGGCATT')

    def test_is_invalid_dna_sequence(self):
        """Check valid bases, invalid symbols and markers for a subsequent FASTA record."""
        # An unsupported symbol returns True; '>' marks a subsequent FASTA record and returns a distinct status.
        self.assertTrue(core.dna.is_invalid_dna_sequence(
        'GTSCATGTATTTGGAGTWTGGYTTCCTCATAYTTATGGTTATCTGGTTACCGCCACATCAHCATTATCXT'))
        self.assertFalse(core.dna.is_invalid_dna_sequence(
        'GTSCATGTATTTGGAGTWTGGYTTCCTCATAYTTATGGTTATCTGGTTACCGCCACATCAHCATTATCNT'))
        self.assertEqual(core.dna.is_invalid_dna_sequence(
        'GTSCATGTA>TTTGGAGTWTGGYTTCCTCATAYTTATGGTTATCTGGTTACCGCCACATCAHCATTATCNT'), 'many genes')
        self.assertTrue(core.dna.is_invalid_dna_sequence(
        'TTGCKKTTTTMTCMTBAABTTATCTHTCVTCTTTTTRTTTCCAAATGTADGGTATGGTTCGTGTCTGAI'))
        self.assertFalse(core.dna.is_invalid_dna_sequence(
        'TTGCKKTTTTMTCMTBAABTTATCTHTCVTCTTTTTRTTTCCAAATGTADGGTATGGTTCGTGTCTGA'))
        self.assertEqual(core.dna.is_invalid_dna_sequence(
        'TTGCKKTTTTMT>CMTBAABTTATCTHTCVTCTTTTTRTTTCCAAATGTADGGTATGGTTCGTGTCTGA'), 'many genes')
        self.assertTrue(core.dna.is_invalid_dna_sequence(
        'CTCAATTCGCFGCGCATTTCATCAGCGATACTGATCAACCTCAGACTTGCAATTTTGCAAACTTTTTTCCCGTAA'))
        self.assertFalse(core.dna.is_invalid_dna_sequence(
        'CTCAATTCGCGGCGCATTTCATCAGCGATACTGATCAACCTCAGACTTGCAATTTTGCAAACTTTTTTCCCGTAA'))
        self.assertEqual(core.dna.is_invalid_dna_sequence(
        'CTCAATTCGCGG>CGCATTTCATCAGCGATACTGATCAACCTCAGACTTGCAATTTTGCAAACTTTTTTCCCGTAA'), 'many genes')




if __name__ == '__main__':
    unittest.main()
