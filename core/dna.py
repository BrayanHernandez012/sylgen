# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.
#
# Copyright © 2026 BrayanHernandez012

"""Helpers for DNA sequences: counting, percentages, complements and validation.

Sequences are plain upper-case ``str`` objects. As well as the four
unambiguous bases (A, T, G and C) they may contain the IUPAC ambiguity codes,
each of which stands for a set of possible bases:

    ====  ===========  ==============
    Code  Name         Stands for
    ====  ===========  ==============
    R     Purine       A or G
    Y     Pyrimidine   C or T
    S     Strong       G or C
    W     Weak         A or T
    K     Keto         G or T
    M     Amino        A or C
    B     Not A        C, G or T
    D     Not C        A, G or T
    H     Not G        A, C or T
    V     Not T        A, C or G
    N     Any base     A, C, G or T
    ====  ===========  ==============

Throughout the package the *known* bases are A, T, G and C, and every other
character counts as *ambiguous*.

The counting and percentage helpers are shared with RNA (see
``core.rna``): they only look at positions, so for RNA the
second count simply holds U instead of T.
"""

import sys
from typing import Literal, TypeAlias


#: The counts returned by ``count_nucleotides``, in this order: A, T, G, C, R,
#: Y, S, W, K, M, B, D, H, V and N, followed by the length of the sequence.
#: For RNA the second count is U instead of T.
NucleotideCounts: TypeAlias = tuple[
    int, int, int, int, int, int, int, int, int, int, int, int, int, int, int, int]

#: The percentages returned by ``calculate_ambiguous_nucleotide_percentages``,
#: in this order: R, Y, S, W, K, M, B, D, H, V and N.
AmbiguousPercentages: TypeAlias = tuple[
    float, float, float, float, float, float, float, float, float, float, float]

#: Show the help text and exit if -h or --help is the only argument.
if sys.argv[1:] in (['-h'], ['--help']):
    print(__doc__)
    sys.exit(0)

#: Every character allowed in a DNA sequence: the four bases and the ambiguity
#: codes.
VALID_DNA_BASES: frozenset[str] = frozenset('ATGCRYSWKMBDHVN')

#: Translation table for ``str.translate`` that replaces each base or code by
#: its complement: A and T pair, G and C pair, R and Y pair, K and M pair, B
#: and V pair, D and H pair, and S, W and N are their own complements.
IUPAC_COMPLEMENT_TABLE: dict[int, int] = str.maketrans('ATGCRYSWKMBDHVN', 'TACGYRSWMKVHDBN')


def count_nucleotides(sequence: str) -> NucleotideCounts:
    """Count each base and each ambiguity code in a sequence.

    Counting is case-sensitive, so lower-case letters are not counted. Pass an
    upper-case sequence, such as the chunks produced by
    ``fasta.read_sequence_chunks``.

    Args:
        sequence: The DNA sequence.

    Returns:
        Sixteen integers: the number of A, T, G, C, R, Y, S, W, K, M, B, D, H,
        V and N, in that order, followed by ``len(sequence)``. The last value
        is the length of the text, so it also includes any invalid
        characters.

    Example:
        >>> count_nucleotides('ATGCNN')
        (1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 6)
    """
    return sequence.count('A'), sequence.count('T'), sequence.count('G'), sequence.count('C'), sequence.count('R'), sequence.count('Y'), sequence.count('S'), sequence.count('W'), sequence.count('K'), sequence.count('M'), sequence.count('B'), sequence.count('D'), sequence.count('H'), sequence.count('V'), sequence.count('N'), len(sequence)

def count_sequence(*data: int) -> tuple[int, int, float, float]:
    """Work out how much of a sequence is known and how much is ambiguous.

    Args:
        *data: Exactly five integers, in this order: the number of A, of T (U
            for RNA), of G and of C, then the total length of the sequence.
            These are the first four counts from ``count_nucleotides``
            followed by its last one.

    Returns:
        A tuple ``(known_bases, ambiguous_bases, known_percentage,
        ambiguous_percentage)``. The known bases are A, T, G and C added
        together, the ambiguous bases are the length minus the known bases,
        and the percentages are relative to the total length.

    Raises:
        ZeroDivisionError: If the total length is zero.

    Example:
        >>> count_sequence(1, 1, 1, 1, 8)
        (4, 4, 50.0, 50.0)
    """
    known_bases = data[0] + data[1] + data[2] + data[3]
    ambiguous_bases = data[4] - known_bases
    return known_bases, ambiguous_bases, (known_bases / data[4]) * 100, (ambiguous_bases / data[4]) * 100

def calculate_base_composition(*data: int) -> tuple[float, float]:
    """Calculate the AT and GC content of a sequence.

    The weak code W (A or T) is counted with AT and the strong code S (G or C)
    with GC, since either base it stands for belongs to the same class. Every
    other ambiguity code is left out of both the totals and the denominator.

    Args:
        *data: Exactly seven integers, in this order: the number of A, of T (U
            for RNA), of W, of G, of C and of S, then the number of known
            bases (A, T, G and C added together).

    Returns:
        A tuple ``(at_percentage, gc_percentage)`` where each value is
        relative to the known bases plus W plus S, so the two add up to 100.
        Returns ``(0.0, 0.0)`` if the number of known bases is zero.

    Example:
        >>> calculate_base_composition(3, 1, 1, 1, 1, 1, 6)
        (62.5, 37.5)
    """
    if not data[6]:
        return 0.0, 0.0
    know_bases = data[6] + (data[2] + data[5])
    return (data[0] + data[1] + data[2]) / know_bases * 100, (data[3] + data[4] + data[5]) / know_bases * 100

def calculate_nucleotide_percentages(*data: int) -> tuple[float, float, float, float]:
    """Express the count of each known base as a percentage of all known bases.

    Args:
        *data: Exactly five integers, in this order: the number of A, of T (U
            for RNA), of G and of C, then the number of known bases.

    Returns:
        The percentages of A, T (U for RNA), G and C, in that order. Returns
        four zeros if the number of known bases is zero.

    Example:
        >>> calculate_nucleotide_percentages(1, 1, 1, 1, 4)
        (25.0, 25.0, 25.0, 25.0)
    """
    if not data[4]:
        return 0.0, 0.0, 0.0, 0.0
    return (data[0] / data[4]) * 100, (data[1] / data[4]) * 100, (data[2] / data[4]) * 100, (data[3] / data[4]) * 100

def calculate_ambiguous_nucleotide_percentages(*data: int) -> AmbiguousPercentages:
    """Express the count of each ambiguity code as a percentage of the length.

    Args:
        *data: Exactly twelve integers, in this order: the number of R, Y, S,
            W, K, M, B, D, H, V and N, then the total length of the sequence
            (not just the ambiguous part).

    Returns:
        The percentage of the total length taken up by each of R, Y, S, W, K,
        M, B, D, H, V and N, in that order. Returns eleven zeros if the length
        is zero.

    Example:
        >>> calculate_ambiguous_nucleotide_percentages(1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 4)
        (25.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 25.0)
    """
    if not data[11]:
        return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    return (data[0] / data[11]) * 100, (data[1] / data[11]) * 100, (data[2] / data[11]) * 100, (data[3] / data[11]) * 100, (data[4] / data[11]) * 100, (data[5] / data[11]) * 100, (data[6] / data[11]) * 100, (data[7] / data[11]) * 100, (data[8] / data[11]) * 100, (data[9] / data[11]) * 100, (data[10] / data[11]) * 100

def get_complement(sequence: str) -> str:
    """Replace every base and ambiguity code by its complement.

    The order is kept, so this is the complement, not the reverse complement.
    To get the reverse complement, reverse the result. Characters that are not
    in ``IUPAC_COMPLEMENT_TABLE`` are left as they are.

    Args:
        sequence: The DNA sequence, in upper case.

    Returns:
        A string of the same length as ``sequence``.

    Example:
        >>> get_complement('ATGCRYKM')
        'TACGYRMK'
    """
    return sequence.translate(IUPAC_COMPLEMENT_TABLE)

def is_invalid_dna_sequence(sequence: str) -> bool | Literal['many genes']:
    """Check a piece of sequence for characters that cannot be part of DNA.

    A true result means that the sequence is *not* acceptable. Note that
    ``'many genes'`` is also truthy, so test for it before treating the
    result as a plain ``bool``.

    Args:
        sequence: The DNA sequence, in upper case. An empty string is valid.

    Returns:
        ``'many genes'`` if the text contains ``>``, which means it has run
        into the header of a second FASTA record. This is checked first.
        Otherwise ``True`` if it holds any character other than A, T, G, C
        and the ambiguity codes (lower-case letters count as invalid), and
        ``False`` if every character is valid.

    Example:
        >>> is_invalid_dna_sequence('ATGCN')
        False
        >>> is_invalid_dna_sequence('ATGCX')
        True
        >>> is_invalid_dna_sequence('ATG>CC')
        'many genes'
    """
    if '>' in sequence:
        return 'many genes'
    return not set(sequence).issubset(VALID_DNA_BASES)
