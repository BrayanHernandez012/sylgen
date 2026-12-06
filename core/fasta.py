# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.
#
# Copyright © 2026 BrayanHernandez012

"""Reading the sequence of a FASTA file in bounded chunks.

Plant chromosomes can run to hundreds of millions of bases, so the helpers
here never load a whole file into memory.
"""

import sys
from collections.abc import Iterable, Iterator


#: Show the help text and exit if -h or --help is the only argument.
if sys.argv[1:] in (['-h'], ['--help']):
    print(__doc__)
    sys.exit(0)

#: Translation table for ``str.translate`` that turns the characters which are
#: not part of the sequence itself (hyphens, which mark alignment gaps, line
#: feeds and carriage returns) into spaces. ``read_sequence_chunks`` removes
#: the spaces afterwards.
FASTA_CLEANUP_TABLE: dict[int, int] = str.maketrans('-\n\r', '   ')


def read_sequence_chunks(fasta_file: Iterable[str], CHUNK_SIZE: int) -> Iterator[str]:
    """Yield the sequence lines of a FASTA file as cleaned, fixed-size chunks.

    Lines are read one at a time and their characters are accumulated until
    ``CHUNK_SIZE`` of them are available, so no more than about one chunk plus
    one line is held in memory, however large the file is.

    Every chunk is converted to upper case and has its hyphens, spaces, line
    feeds and carriage returns removed. This clean-up happens after the chunk
    has been cut, so a chunk that contained any of those characters is shorter
    than ``CHUNK_SIZE``. Other white space inside a line, such as a tab, is
    kept, and the validators will report it as an invalid character.

    The header line is not interpreted. Leave ``fasta_file`` positioned after
    it, otherwise the header text becomes part of the sequence. A ``>`` that
    turns up later, the start of a second record, is passed through untouched
    so that the validators (for example ``dna.is_invalid_dna_sequence``) can
    detect it.

    Args:
        fasta_file: An iterable of text lines, normally a file opened in text
            mode and already positioned at the first sequence line.
        CHUNK_SIZE: The number of characters to accumulate before cutting a
            chunk. It must be at least 1; with 0 the generator never ends.

    Yields:
        The cleaned chunks, in file order. Every chunk but the last is cut
        from exactly ``CHUNK_SIZE`` accumulated characters, and the last one
        holds whatever is left over. Nothing is yielded for an empty file.

    Example:
        The first chunk is cut from ``'ac g'`` and the second from ``'tAC-'``,
        so both lose a character in the clean-up:

        >>> list(read_sequence_chunks(['ac gt\\n', 'AC-GT\\n'], 4))
        ['ACG', 'TAC', 'GT']
    """
    remaining_bases=''

    for sequence_line in fasta_file:
        remaining_bases += sequence_line.strip()

        while len(remaining_bases) >= CHUNK_SIZE:
            yield remaining_bases[:CHUNK_SIZE].upper().translate(FASTA_CLEANUP_TABLE).replace(' ', '')
            remaining_bases = remaining_bases[CHUNK_SIZE:]

    if remaining_bases:
        yield remaining_bases.upper().translate(FASTA_CLEANUP_TABLE).replace(' ', '')
