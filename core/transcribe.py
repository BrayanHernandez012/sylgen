# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.
#
# Copyright © 2026 BrayanHernandez012

"""Transcription of a DNA sequence into RNA."""

import sys


#: Show the help text and exit if -h or --help is the only argument.
if sys.argv[1:] in (['-h'], ['--help']):
    print(__doc__)
    sys.exit(0)

#: Translation table for ``str.translate`` that replaces each DNA base or
#: ambiguity code by the RNA base or code that pairs with it: A becomes U, T
#: becomes A, G becomes C, C becomes G, R and Y swap, K and M swap, B and V
#: swap, D and H swap, and S, W and N stay as they are.
RNA_TRANSCRIPTION_TABLE: dict[int, int] = str.maketrans('ATGCRYSWKMBDHVN', 'UACGYRSWMKVHDBN')


def transcribe(seq: str) -> str:
    """Transcribe a DNA sequence into RNA.

    Each base is replaced by the RNA base that pairs with it (see
    ``RNA_TRANSCRIPTION_TABLE``). The result has the same length and the same
    left-to-right order as the input; it is not reversed. Note that this is
    not just T replaced by U: an A in the input becomes U, but a T becomes A.
    Characters that are not in the table are left as they are.

    Args:
        seq: The DNA sequence, in upper case.

    Returns:
        The RNA sequence, in upper case.

    Example:
        >>> transcribe('ATGCN')
        'UACGN'
    """
    return seq.translate(RNA_TRANSCRIPTION_TABLE)
