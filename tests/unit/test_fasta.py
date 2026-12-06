# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.
#
# Copyright © 2026 BrayanHernandez012

"""Unit tests for reading FASTA sequences in chunks.

The tests use short and long FASTA fixtures to check sequence content, chunk
size and ordering.
"""

import sys
import unittest
from pathlib import Path
import core.fasta


# Show the help text and exit if -h or --help is the only argument.
if sys.argv[1:] in (['-h'], ['--help']):
    print(__doc__)
    sys.exit(0)

class TestFasta(unittest.TestCase):
    """Test reading FASTA sequences in chunks."""

    def test_fasta(self):
        """Check that a long FASTA sequence is cleaned and returned in order."""
        # Line breaks and indentation keep long expected sequences readable; normalise them before comparison.
        expected_chunks=['''ATTTCGTGGTACATCGTCGGGGGCGAAAATTACTATACCGCACGCCTTGGATCGGCTGTGTCTAGTTGCAAGAAAAGTGGATATCCTGCGCGACTGAACGGATTAATATATCGCTCGA
                            TTACCTGCTATATTGTGAAGCAGACCGCCTGCGTTATCCGAATCCGCCCCCAGGACTAACAGACGGAGCAACGTAATAAGTAGCATAAACTTACTGCACTGGCGGAAGCCGCTTCCTGCC
                            GCGTGGTTACAGGGACCCTCAGTTCTCGGACACGTTCAGAGGGTGCTTAAAAAACCCACGACGGTAGAATGTAACAACCGGTTGTTCCGGAACCCTTCATCATACCTGTGACTGCCCTGG
                            GTCGGAGAGCGGGACTCTGGGATTATCGGATGCGTCTGGTATTCTTACTACGCACACCTGCGACAATTCATAACGCCTAGGTAAATACGTCCTCCCAGTCCCTTGGCCCTTGTACATTCC
                            ACTATTGGGCAACGAGTCAGCCGTTGACCGCCGTGACGTCACAGTCGAAGTTTCTACTAGGGGTTGGTACAGAGCACGAAGCTGCTCTTGGAGTTGAACTTCAAAAAGATGACGTAATGT
                            ATAGGAAGAAAATCAGCTGAGTCGACCAGGGAGCGATTTCCCCGAGTATATCCTAGTCGCAATGCGAGACCACTAATTTTGATACGATCATTTCTCGGGTCTGGTCGTTGGGTGTGACCA
                            GGGGCAGCGCCGAGCCCCCTCGCACGCTCGAATTAACACCCGAACACCGTGGAGATGAGGCCGTAAGTGTCCCCGTTTAGGCAATTCCCCCCAATGTGCGGGAGCGTCTTTAGAAGGGAA
                            TGATGAGTTGACAACATAGTCACGATGCCCAGGGCTCGAGCTGAAGGCTAGAACCAAGCGTCGGTATCTCTTCCTCGACGACTCGCGCACCGTGAGCCTGAGCTTGCTAGTTTGTACGGC
                            ACTCGTTATCTAAGTGTTGCTAGTTTAAGCTTTGGGAAAGGAACGAGTGAGCCCGCCAAAACTCAACTGGACACATTGAAAGGTGTATATCA''',
            '''TGCCGTGTCGTAGACAGAACTAGTAGACCCCTATCAGCGTCTTGGGTTAACAATCAAGAGTTTGAGACCGGGCGCTGAAGACAACGGGTTTGATCGTCATTTCCGCAAATGCGAGCC
                            AACAATCAGATTGCATGCGTGCCCGTTAGACAGGCTGTCATGGATGCAACACAGAGGGAATGGCTGATCCTTCAGCTATAGTAAGCCGGTGGCAAAGTAGCGACCAACGCTAAGATCGGG
                            TAGTCATGAGTTTAAATGGTCTGACCATCGCGGACCTCTGCAGCTCTGTATCAGCCAAAAGGCGAGCGACCCCTTGCGTGGTCCATGACAAAGGATGACTACAGAGGTACAGCAAGGTGC
                            GGCAAAATAAATGACCGGATAACACCTGTTCTTTTATAACGCAACACCACCAGCGGAAGATACCGAGGGCTCGGCCGTTTAGAACGCGCGTTGTCTTCAGAAAATAAAGTGATGTCTGAG
                            TATAGATTACATGTCTTTAATAGGTGTTGGCTCCTTGCAGTGCAATACTTGGGTGCGTTCGGAACCTCTTACCTCACACTTAGTCCAGAAGGTGCTAAATTATTAGCGTTTGGACAAGGT
                            GCACAAATGTCTTGTCGTAGCGGGCAATAACGGACATCTGTAACGAAGCCAACGCATTGTCCTAGTACAGGTATCGAGCTAGTCCTTATATTTCGCATTGGTGGACCGTGTCGTTGACAT
                            AGTCACAGCCACCGGGGTAACTGTCGCGTTACTCAAGATAGGCTGTGTGCCTAGCCCCTGGCACAATTCAAGTACGCTGTCTTATGAATTATCACTGGGGTGGATCTTACTGTCGGCGGC
                            GTCCTTATCACGTTGAAGACGGAGTCCATGCGCTGCCAGGATGTTCGCACCGAAGTTTCCGAAGGTCCGATATCGTGTGGATGAATGACCGAGCGTTACTTCGGAGGTTCTCACGTCCTA
                            TGTGGTACTGACACTGTCGAATCTCGGATAAAGTGCTAACCTGCCCGCGAGGATTACGCTTGCAGTGAAACGTACCGAGGGTCCCCTCGCCAT''',
        ]
        sequence_chunks=[]
        # Remove presentation whitespace from the expected sequences before comparison.
        expected_chunks = [
            ''.join(chunk.split())
            for chunk in expected_chunks
        ]

        with open(Path(__file__).parent / 'data' / 'sequence.fasta') as fasta_file:
            # Collect the yielded chunks in the same order as the sequence appears in the file.
            for sequence_chunk in core.fasta.read_sequence_chunks(fasta_file, 1050):
                sequence_chunks.append(sequence_chunk)
            self.assertEqual(sequence_chunks, expected_chunks)

    def test_shortest_fasta(self):
        """Check that a short FASTA sequence is returned in a single chunk."""
        # This fixture is shorter than the requested chunk size.
        expected_sequence=['''TCCTTCCTGGATGCAAAACGTATCGGTCGAGCGGGTTAATCTCGTAAGGTGCCGAGCAGATTGGAGAGCA
                            TGGTTAATGTGCTCAAGCGGATGCCGCCGCACGGCTATGTATGACTGCGGGGTTGCTACATGGTTCTAGC
                            CCTACTTACGTGTTGAGTATACCTTGTATGCCCCGCTAAGCCCTGGACGAATGCATCCGCGTTGCGTATC
                            CACTGTCTTCCTGAATCCTACTTTGGGTGTCGCATATGACCCCGTTCTGGAATGGTGTTCAATCTGACGA
                            ATACGTCGACGATATACGGTAACGTGACTTTTGGTTGACTCGCGCTGTCTTTAGCGTTGAAAAGGCCAA
                            CGAGGAGAAACTTGGTATCCACCCTGTATCAAGCGTGGTCAGCCGACGAGTTGCTCGACTCTCTATCTAC
                            GCGGCGAAATTGCTGAAAGTAAAACAGCGGTGGTATACGGATTGGAACTCACGCTCAGGTAACACGAAAC
                            TTTATAATCATGTGCGAGCAGGTCAGCACTACTTGGCGGGCACATTCGCGCGCCAAATATCGATAAAATC
                            GAACCGCGGAGGAACAGTGGGCTGACACGGAATCGAATAC''',
        ]
        sequence=[]
        expected_sequence = [
            ''.join(chunk.split())
            for chunk in expected_sequence
        ]

        with open(Path(__file__).parent / 'data' / 'short_sequence.fasta') as fasta_file:
            # Collect every yielded chunk to check its content, count and order.
            for sequence_chunk in core.fasta.read_sequence_chunks(fasta_file, 1050):
                sequence.append(sequence_chunk)
            self.assertEqual(sequence, expected_sequence)




if __name__ == '__main__':
    unittest.main()
