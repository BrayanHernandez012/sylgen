# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.
#
# Copyright © 2026 BrayanHernandez012

"""Integration tests for the command-line tools and ``sylgen`` launcher.

The suite exercises the scripts and launcher as real child processes, using
files, standard input and pseudo-terminals where supported. Shared process
helpers, fixture builders and report parsers are defined in ``helpers.py``.
"""

import sys


#: Show the help text and exit if -h or --help is the only argument.
if sys.argv[1:] in (['-h'], ['--help']):
    print(__doc__)
    sys.exit(0)
