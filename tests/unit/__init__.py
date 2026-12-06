# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.
#
# Copyright © 2026 BrayanHernandez012

"""Unit tests for the ``core`` package.

Each test module covers one area in isolation: DNA analysis, FASTA chunk
reading, RNA analysis, or DNA-to-RNA transcription. The tests call package
helpers directly and use the FASTA fixtures in the ``data`` subdirectory.
"""

import sys


#: Show the help text and exit if -h or --help is the only argument.
if sys.argv[1:] in (['-h'], ['--help']):
    print(__doc__)
    sys.exit(0)
