# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.
#
# Copyright © 2026 BrayanHernandez012

"""Reusable helpers for processing plant DNA and RNA sequences.

The package is organised into focused submodules:
    dna: Count nucleotides, calculate percentages and base composition, find
        complements, and validate DNA sequences.
    rna: Count nucleotides, find complements, and validate RNA sequences.
    fasta: Read FASTA sequence data as cleaned, bounded-size chunks.
    transcribe: Transcribe DNA bases and IUPAC ambiguity codes into RNA.

The package root does not re-export functions. Import helpers from their
respective submodules, such as ``core.dna``.
"""

import sys


#: Show the help text and exit if -h or --help is the only argument.
if sys.argv[1:] in (['-h'], ['--help']):
    print(__doc__)
    sys.exit(0)