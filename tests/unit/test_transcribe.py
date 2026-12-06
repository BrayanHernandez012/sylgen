# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.
#
# Copyright © 2026 BrayanHernandez012

"""Unit tests for transcription of DNA sequences into RNA.

The tests check canonical bases, IUPAC ambiguity codes, sequence order and
length, and empty input.
"""

import sys
import unittest
import core.transcribe


# Show the help text and exit if -h or --help is the only argument.
if sys.argv[1:] in (['-h'], ['--help']):
    print(__doc__)
    sys.exit(0)

class TestTranscribe(unittest.TestCase):
    """Test transcription of DNA sequences into RNA."""

    def test_transcribe(self):
        """Check base-by-base transcription and preservation of sequence order and length."""
        # The examples cover bases and IUPAC codes; the final case checks empty input.
        self.assertEqual(core.transcribe.transcribe(
        'GTSCATGTATTTGGAGTWTGGYTTCCTCATAYTTATGGTTATCTGGTTACCGCCACATCAHCATTATCNT'),
        'CASGUACAUAAACCUCAWACCRAAGGAGUAURAAUACCAAUAGACCAAUGGCGGUGUAGUDGUAAUAGNA')
        self.assertEqual(core.transcribe.transcribe(
        'TTGCKKTTTTMTCMTBAABTTATCTHTCVTCTTTTTRTTTCCAAATGTADGGTATGGTTCGTGTCTGA'),
        'AACGMMAAAAKAGKAVUUVAAUAGADAGBAGAAAAAYAAAGGUUUACAUHCCAUACCAAGCACAGACU')
        self.assertEqual(core.transcribe.transcribe(
        'CTCAATTCGCGGCGCATTTCATCAGCGATACTGATCAACCTCAGACTTGCAATTTTGCAAACTTTTTTCCCGTAA'),
        'GAGUUAAGCGCCGCGUAAAGUAGUCGCUAUGACUAGUUGGAGUCUGAACGUUAAAACGUUUGAAAAAAGGGCAUU')
        self.assertEqual(core.transcribe.transcribe(
        'NNNNNVVBVHHYRKKSSWMNHHHHHHHHYBBNNNNNWWWWWWWKMRRRRSSWYHHNNNKKKKWWWWWBBHSKK'),
        'NNNNNBBVBDDRYMMSSWKNDDDDDDDDRVVNNNNNWWWWWWWMKYYYYSSWRDDNNNMMMMWWWWWVVDSMM')
        self.assertEqual(core.transcribe.transcribe(''),'')




if __name__ == '__main__':
    unittest.main()
