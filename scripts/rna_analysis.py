# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.
#
# Copyright © 2026 BrayanHernandez012

"""Print an analysis report for the RNA sequence in a FASTA file.

Run it from the root of the project, so that ``core`` can be
imported, normally through ``sylgen``::

    python -m scripts.rna_analysis [FASTA_FILE]

If ``FASTA_FILE`` is omitted and standard input is not a terminal, the FASTA
data is read from standard input instead. The file must hold a single record
whose sequence uses only A, U, G, C and the IUPAC ambiguity codes (see
``core.rna``).

The report is written to standard output and is at most 80 characters wide. It
shows, in order: the header, the length, the split between known and
ambiguous bases (only when some are ambiguous), the composition of the four
known bases, the composition of the ambiguity codes that occur, the AU and GC
content, and the reverse complement of the sequence.

Every error is reported on standard error as an ``Error: ...`` message, and
the process then exits with status 1.
"""

import mmap
import os
import shutil
import sys
import tempfile
from typing import Any
from core.dna import (
    calculate_ambiguous_nucleotide_percentages,
    calculate_base_composition,
    calculate_nucleotide_percentages,
    count_sequence,
)
from core.fasta import read_sequence_chunks
from core.rna import (
    count_nucleotides,
    get_complement,
    is_invalid_rna_sequence,
)


def main() -> None:
    """Validate the input, count its bases and print the report.

    The sequence is never held in memory as a whole. The file is read in
    chunks of ``CHUNK_SIZE`` (4095) characters, in up to three passes:

    1. Validation and counting. The header is the first non-blank line, if it
       starts with ``>``; otherwise the header is reported as
       ``Header not found`` and reading starts from the top of the file. A
       header longer than ``CHUNK_SIZE`` sets ``header_is_bigger`` so that it
       is read again later and printed piece by piece. Each chunk of the
       sequence is validated and its counts are added to the running totals.
    2. The report. The totals are turned into percentages and printed. If the
       header is bigger than one chunk, it is read again at this point.
    3. The reverse complement. The file is memory-mapped and read backwards,
       one block at a time, so that the complement of each block can be
       printed as soon as it has been read.

    When there is no file argument, standard input is first copied to a
    temporary file, because the later passes need to read the data again. That
    file is always deleted before the function returns.

    Nothing is returned; the report goes to standard output.

    Raises:
        SystemExit: With an ``Error: ...`` message (exit status 1) if more than
            one argument is given; if there is no file argument and nothing
            is piped in; if the file is missing, is a directory or cannot be
            read; if it is not valid UTF-8; if it contains an invalid
            character or more than one record; if no sequence follows the
            header; or if the receiving end of the output pipe is closed.
    """

    # Show the help text and exit if -h or --help is the only argument.
    if sys.argv[1:] in (['-h'], ['--help']):
        print(__doc__)
        sys.exit(0)
    # Running totals. The order of the keys matters: count_sequence() takes
    # these values as positional arguments (A, U, G, C, then the length).
    nucleotide_counts={
        'A': 0,
        'U': 0,
        'G': 0,
        'C': 0,
        'length': 0,
    }
    # One entry per ambiguity code: [name, count, percentage of the length].
    ambiguous_nucleotide_counts: dict[str, list[Any]]={
        'R': ['Purine', 0, 0.0],
        'Y': ['Pyrimidine', 0, 0.0],
        'S': ['Strong', 0, 0.0],
        'W': ['Weak', 0, 0.0],
        'K': ['Keto', 0, 0.0],
        'M': ['Amino', 0, 0.0],
        'B': ['Not A', 0, 0.0],
        'D': ['Not C', 0, 0.0],
        'H': ['Not G', 0, 0.0],
        'V': ['Not U', 0, 0.0],
        'N': ['Any base', 0, 0.0],
    }
    ambiguous_present=[]  # One flag per ambiguity code: does it occur?
    CHUNK_SIZE=4095  # Characters read from the file at a time.
    LINE_WIDTH=80  # Width, in characters, of every line of output.

    file_path=None  # The FASTA file; a temporary copy when the data is piped in.
    is_temp_file=False  # True if file_path is that temporary copy (deleted on exit).
    header_is_bigger=False  # True if the header is longer than CHUNK_SIZE.
    header_start=0  # Position in the file, as given by tell(), where the header starts.

    if len(sys.argv) == 2:
        file_path = sys.argv[1]
    elif len(sys.argv) > 2:
        sys.exit('\nError: expected exactly one input file.')
    elif not sys.stdin.isatty():
        temp_file = tempfile.NamedTemporaryFile(delete=False, mode='wb', suffix='.fasta')
        shutil.copyfileobj(sys.stdin.buffer, temp_file)
        file_path = temp_file.name
        temp_file.close()
        is_temp_file=True
    else:
        sys.exit('\nError: provide a FASTA file or pipe input.')

    try:
        try:
            # Pass 1: find the header, then validate and count the sequence.
            with open(file_path) as fasta_file:
                header_start = fasta_file.tell()
                first_chunk = fasta_file.readline(CHUNK_SIZE)
                while first_chunk and not first_chunk.strip():
                    header_start = fasta_file.tell()
                    first_chunk = fasta_file.readline(CHUNK_SIZE)
                if first_chunk.strip().startswith('>'):
                    sequence_header = first_chunk.removeprefix('>').rstrip('\n')
                    header_is_bigger = '\n' not in first_chunk
                    while '\n' not in first_chunk:
                        first_chunk = fasta_file.readline(CHUNK_SIZE)
                        if not first_chunk:
                            break
                else:
                    sequence_header='Header not found'
                    fasta_file.seek(0)

                for sequence_chunk in read_sequence_chunks(fasta_file, CHUNK_SIZE):
                    validation_result = is_invalid_rna_sequence(sequence_chunk)
                    if validation_result == 'many genes':
                        sys.exit('\nError: multiple FASTA records detected.'
                                '\nOnly one sequence per file is supported.')
                    if validation_result:
                        sys.exit('\nError: invalid RNA sequence.'
                                '\nOnly A, U, G, C and the IUPAC ambiguity codes '
                                '(R, Y, S, W, K, M, B, D, H, V, N) are supported.')

                    adenine_count, uracil_count, guanine_count, cytosine_count, purine_count, pyrimidine_count, strong_count, weak_count, keto_count, amino_count, not_a_count, not_c_count, not_g_count, not_u_count, any_base_count, chunk_length = count_nucleotides(sequence_chunk)
                    nucleotide_counts['A'] += adenine_count
                    nucleotide_counts['U'] += uracil_count
                    nucleotide_counts['G'] += guanine_count
                    nucleotide_counts['C'] += cytosine_count
                    nucleotide_counts['length'] += chunk_length
                    ambiguous_nucleotide_counts['R'][1] += purine_count
                    ambiguous_nucleotide_counts['Y'][1] += pyrimidine_count
                    ambiguous_nucleotide_counts['S'][1] += strong_count
                    ambiguous_nucleotide_counts['W'][1] += weak_count
                    ambiguous_nucleotide_counts['K'][1] += keto_count
                    ambiguous_nucleotide_counts['M'][1] += amino_count
                    ambiguous_nucleotide_counts['B'][1] += not_a_count
                    ambiguous_nucleotide_counts['D'][1] += not_c_count
                    ambiguous_nucleotide_counts['H'][1] += not_g_count
                    ambiguous_nucleotide_counts['V'][1] += not_u_count
                    ambiguous_nucleotide_counts['N'][1] += any_base_count

            if not nucleotide_counts['length']:
                sys.exit('\nError: invalid FASTA file.'
                        '\nNo sequence was found after the header.')
        except FileNotFoundError:
            sys.exit(f'\nError: File not found: "{file_path}".'
                    '\nCheck that the file path is correct.')
        except IsADirectoryError:
            sys.exit(f'\nError: "{file_path}" is a directory, not a file.'
                '\nProvide the path to a FASTA file.')
        except PermissionError:
            sys.exit(f'\nError: cannot read "{file_path}".'
                '\nCheck that you have permission to access the file.')

        # Pass 2: turn the totals into percentages and print the report.
        known_bases, ambiguous_bases, known_bases_percentage, ambiguous_bases_percentage = count_sequence(*nucleotide_counts.values())
        adenine_percentage, uracil_percentage, guanine_percentage, cytosine_percentage = calculate_nucleotide_percentages(nucleotide_counts['A'], nucleotide_counts['U'], nucleotide_counts['G'], nucleotide_counts['C'], known_bases)
        purine_percentage, pyrimidine_percentage, strong_percentage, weak_percentage, keto_percentage, amino_percentage, not_a_percentage, not_c_percentage, not_g_percentage, not_u_percentage, any_base_percentage = calculate_ambiguous_nucleotide_percentages(
        ambiguous_nucleotide_counts['R'][1], ambiguous_nucleotide_counts['Y'][1], ambiguous_nucleotide_counts['S'][1], ambiguous_nucleotide_counts['W'][1], ambiguous_nucleotide_counts['K'][1], ambiguous_nucleotide_counts['M'][1], ambiguous_nucleotide_counts['B'][1], ambiguous_nucleotide_counts['D'][1], ambiguous_nucleotide_counts['H'][1], ambiguous_nucleotide_counts['V'][1], ambiguous_nucleotide_counts['N'][1], nucleotide_counts['length'],)
        au_percentage, gc_percentage = calculate_base_composition(nucleotide_counts['A'], nucleotide_counts['U'], ambiguous_nucleotide_counts['W'][1], nucleotide_counts['G'], nucleotide_counts['C'], ambiguous_nucleotide_counts['S'][1], known_bases)

        write_bases_length = 'bases' if nucleotide_counts['length'] != 1 else 'base'
        write_known_bases_length = 'bases' if known_bases != 1 else 'base'
        write_ambiguous_bases_length = 'bases' if ambiguous_bases != 1 else 'base'
        pad = max(7, len(f'{nucleotide_counts["length"]:,}'))

        ambiguous_nucleotide_counts['R'][2] = purine_percentage
        ambiguous_nucleotide_counts['Y'][2] = pyrimidine_percentage
        ambiguous_nucleotide_counts['S'][2] = strong_percentage
        ambiguous_nucleotide_counts['W'][2] = weak_percentage
        ambiguous_nucleotide_counts['K'][2] = keto_percentage
        ambiguous_nucleotide_counts['M'][2] = amino_percentage
        ambiguous_nucleotide_counts['B'][2] = not_a_percentage
        ambiguous_nucleotide_counts['D'][2] = not_c_percentage
        ambiguous_nucleotide_counts['H'][2] = not_g_percentage
        ambiguous_nucleotide_counts['V'][2] = not_u_percentage
        ambiguous_nucleotide_counts['N'][2] = any_base_percentage

        print('\n' + '=' * LINE_WIDTH)
        print('RNA SEQUENCE ANALYSIS'.center(LINE_WIDTH))
        print('=' * LINE_WIDTH)
        # A header longer than one chunk is read again here and printed piece
        # by piece, so it is never held in memory in one go.
        if header_is_bigger:
            with open(file_path) as fasta_file:
                fasta_file.seek(header_start)
                pending_header=''
                is_first_chunk=True
                while True:
                    raw_chunk = fasta_file.readline(CHUNK_SIZE)
                    if not raw_chunk:
                        break
                    if is_first_chunk:
                        chunk_text = raw_chunk.lstrip().removeprefix('>').lstrip()
                        is_first_chunk=False
                    else:
                        chunk_text = raw_chunk
                    has_new_line = '\n' in chunk_text
                    if has_new_line:
                        chunk_text = chunk_text.split('\n')[0].rstrip('\r')
                    pending_header += chunk_text
                    full_lines_end = len(pending_header) - len(pending_header) % LINE_WIDTH
                    for i in range(0, full_lines_end, LINE_WIDTH):
                        print(pending_header[i:i+LINE_WIDTH])
                    pending_header = pending_header[full_lines_end:]
                    if has_new_line:
                        break
                if pending_header:
                    print(pending_header)
        else:
            sequence_header = sequence_header.strip().removeprefix('>')
            for i in range(0, len(sequence_header), LINE_WIDTH):
                print(sequence_header[i:i+LINE_WIDTH])

        print(f'Length: {nucleotide_counts["length"]:,} {write_bases_length}')
        print(f'Known bases: {known_bases:,} {write_known_bases_length} ({known_bases_percentage:.2f}%)') if known_bases_percentage != 100.0 else None
        print(f'Ambiguous bases: {ambiguous_bases:,} {write_ambiguous_bases_length} ({ambiguous_bases_percentage:.2f}%)') if ambiguous_bases else None
        print('\nNUCLEOTIDE COMPOSITION')
        print('-' * (33 + pad))
        print(' Base' + ' ' * (pad + 4) + 'Count     % of known')
        print('-' * (33 + pad))
        print(f'Adenine (A)   {nucleotide_counts["A"]:>{pad},}     {adenine_percentage:>6.2f}%')
        print(f'Uracil (U)    {nucleotide_counts["U"]:>{pad},}     {uracil_percentage:>6.2f}%')
        print(f'Guanine (G)   {nucleotide_counts["G"]:>{pad},}     {guanine_percentage:>6.2f}%')
        print(f'Cytosine (C)  {nucleotide_counts["C"]:>{pad},}     {cytosine_percentage:>6.2f}%')

        for ambiguous_item in ambiguous_nucleotide_counts.items():
            ambiguous_present.append(True) if ambiguous_item[1][1] > 0 else ambiguous_present.append(False)
        if any(is_present for is_present in ambiguous_present) :
            print('\nAMBIGUOUS NUCLEOTIDE COMPOSITION')
            print('-' * (33 + pad))
            print(' Base' + ' ' * (pad + 5) + 'Count     % of total')
            print('-' * (33 + pad))
            for ambiguous_item in ambiguous_nucleotide_counts.items():
                if ambiguous_item[1][1] > 0:
                    print(f'{ambiguous_item[1][0]} ({ambiguous_item[0][0]})'.ljust(15), end='')
                    print(f'{ambiguous_item[1][1]:>{pad},}     {ambiguous_item[1][2]:>6.2f}%')

        print('\nBASE-PAIR CONTENT')
        print(f'AU content: {au_percentage:.2f}%')
        print(f'GC content: {gc_percentage:.2f}%')

        print('\nREVERSE COMPLEMENT')
        # Pass 3: walk backwards from the end of the file, one block at a time,
        # complementing each block. Bytes that are not valid UTF-8 are ignored
        # here, because pass 1 has already rejected such a file.
        with open(file_path, 'rb') as fasta_file:
            sequence_start=0
            first_line = fasta_file.readline(CHUNK_SIZE)
            while first_line and not first_line.strip():
                first_line = fasta_file.readline(CHUNK_SIZE)
            if first_line.strip().startswith(b'>'):
                while b'\n' not in first_line:
                    first_line = fasta_file.readline(CHUNK_SIZE)
                    if not first_line:
                        break
                sequence_start = fasta_file.tell()
            with mmap.mmap(fasta_file.fileno(), 0, access=mmap.ACCESS_READ) as data:
                pending_bases=''
                block_end = len(data)
                while block_end > sequence_start:
                    block_start = max(sequence_start, block_end - CHUNK_SIZE)
                    block = data[block_start:block_end].decode('utf-8', errors='ignore').upper().replace('-', '').replace('\r', '')
                    block_end = block_start
                    block = ''.join(block.split())
                    pending_bases += get_complement(block)[::-1]
                    full_lines_end = len(pending_bases) - len(pending_bases) % LINE_WIDTH
                    for i in range(0, full_lines_end, LINE_WIDTH):
                        print(pending_bases[i:i+LINE_WIDTH])
                    pending_bases = pending_bases[full_lines_end:]
                if pending_bases:
                    print(pending_bases)

        print('=' * LINE_WIDTH)

    except UnicodeDecodeError:
        sys.exit(f'\nError: "{file_path}" is not valid UTF-8.'
            '\nSave the file as UTF-8 and try again.')
    except BrokenPipeError:
        sys.exit('\nError: output was interrupted because the receiving command closed the pipe.'
            '\nLet the command read the full report, or redirect the output to a file.')
    finally:
        if is_temp_file and file_path and os.path.exists(file_path):
            os.remove(file_path)




if __name__ == '__main__':
    main()
