# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.
#
# Copyright © 2026 BrayanHernandez012

"""Helpers for RNA sequences: counting, complements and validation.

RNA uses uracil (U) where DNA uses thymine (T). Apart from that, sequences are
plain upper-case ``str`` objects that may also contain the IUPAC ambiguity
codes, each of which stands for a set of possible bases:

    ====  ===========  ==============
    Code  Name         Stands for
    ====  ===========  ==============
    R     Purine       A or G
    Y     Pyrimidine   C or U
    S     Strong       G or C
    W     Weak         A or U
    K     Keto         G or U
    M     Amino        A or C
    B     Not A        C, G or U
    D     Not C        A, G or U
    H     Not G        A, C or U
    V     Not U        A, C or G
    N     Any base     A, C, G or U
    ====  ===========  ==============

The counting and percentage helpers that are not repeated here
(``count_sequence``, ``calculate_base_composition``,
``calculate_nucleotide_percentages`` and
``calculate_ambiguous_nucleotide_percentages``) live in
``core.dna`` and work for RNA as well: they only look at
positions, so the second count simply holds U instead of T.
"""

import sys
from typing import Literal
from core.dna import NucleotideCounts


#: Show the help text and exit if -h or --help is the only argument.
if sys.argv[1:] in (['-h'], ['--help']):
    print(__doc__)
    sys.exit(0)

#: Every character allowed in an RNA sequence: the four bases and the ambiguity
#: codes.
VALID_RNA_BASES: frozenset[str] = frozenset('AUGCRYSWKMBDHVN')

#: Translation table for ``str.translate`` that replaces each base or code by
#: its complement: A and U pair, G and C pair, R and Y pair, K and M pair, B
#: and V pair, D and H pair, and S, W and N are their own complements.
IUPAC_COMPLEMENT_TABLE: dict[int, int] = str.maketrans('AUGCRYSWKMBDHVN', 'UACGYRSWMKVHDBN')


def count_nucleotides(sequence: str) -> NucleotideCounts:
    """Count each base and each ambiguity code in an RNA sequence.

    Counting is case-sensitive, so lower-case letters are not counted. Pass an
    upper-case sequence, such as the chunks produced by
    ``fasta.read_sequence_chunks``.

    Args:
        sequence: The RNA sequence.

    Returns:
        Sixteen integers: the number of A, U, G, C, R, Y, S, W, K, M, B, D, H,
        V and N, in that order, followed by ``len(sequence)``. The last value
        is the length of the text, so it also includes any invalid
        characters.

    Example:
        >>> count_nucleotides('AUGCNN')
        (1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 6)
    """
    return sequence.count('A'), sequence.count('U'), sequence.count('G'), sequence.count('C'), sequence.count('R'), sequence.count('Y'), sequence.count('S'), sequence.count('W'), sequence.count('K'), sequence.count('M'), sequence.count('B'), sequence.count('D'), sequence.count('H'), sequence.count('V'), sequence.count('N'), len(sequence)

def get_complement(sequence: str) -> str:
    """Replace every base and ambiguity code by its complement.

    The order is kept, so this is the complement, not the reverse complement.
    To get the reverse complement, reverse the result. Characters that are not
    in ``IUPAC_COMPLEMENT_TABLE`` are left as they are.

    Args:
        sequence: The RNA sequence, in upper case.

    Returns:
        A string of the same length as ``sequence``.

    Example:
        >>> get_complement('AUGCRYKM')
        'UACGYRMK'
    """
    return sequence.translate(IUPAC_COMPLEMENT_TABLE)

def is_invalid_rna_sequence(sequence: str) -> bool | Literal['many genes']:
    """Check a piece of sequence for characters that cannot be part of RNA.

    A true result means that the sequence is *not* acceptable. Note that
    ``'many genes'`` is also truthy, so test for it before treating the
    result as a plain ``bool``.

    Args:
        sequence: The RNA sequence, in upper case. An empty string is valid.

    Returns:
        ``'many genes'`` if the text contains ``>``, which means it has run
        into the header of a second FASTA record. This is checked first.
        Otherwise ``True`` if it holds any character other than A, U, G, C
        and the ambiguity codes (a T or a lower-case letter counts as
        invalid), and ``False`` if every character is valid.

    Example:
        >>> is_invalid_rna_sequence('AUGCN')
        False
        >>> is_invalid_rna_sequence('AUGCT')
        True
        >>> is_invalid_rna_sequence('AUG>CC')
        'many genes'
    """
    if '>' in sequence:
        return 'many genes'
    return not set(sequence).issubset(VALID_RNA_BASES)
