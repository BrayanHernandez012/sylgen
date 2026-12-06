# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.
#
# Copyright © 2026 BrayanHernandez012

"""Transcribe the noncoding DNA sequence in a FASTA file into RNA and print it.

Run it from the root of the project, so that ``core`` can be
imported, normally through ``sylgen``::

    python -m scripts.transcription [FASTA_FILE]

If ``FASTA_FILE`` is omitted and standard input is not a terminal, the FASTA
data is read from standard input instead. The file must hold a single record
whose sequence uses only A, T, G, C and the IUPAC ambiguity codes (see
``core.dna``).

The input sequence is treated as the noncoding DNA strand. Its bases are
complemented with the corresponding RNA bases, then the order is reversed to
write the transcript 5' to 3'. The output is at most 80 characters wide and
shows, in order: a title, the header, the length, a line of dashes, the
transcribed sequence (see ``core.transcribe``) and a closing
line of equals signs.

Every error is reported on standard error as an ``Error: ...`` message, and
the process then exits with status 1.
"""

import mmap
import os
import shutil
import sys
import tempfile
from core.dna import is_invalid_dna_sequence
from core.fasta import read_sequence_chunks
from core.transcribe import transcribe


def main() -> None:
    """Validate the input and print its RNA transcript in 5' to 3' order.

    The sequence is never held in memory as a whole. The file is read in
    chunks of ``CHUNK_SIZE`` (4095) characters, in up to three passes:

    1. Validation. The header is the first non-blank line, if it starts with
       ``>``; otherwise the header is reported as ``Header not found`` and
       reading starts from the top of the file. A header longer than
       ``CHUNK_SIZE`` sets ``header_is_bigger`` so that it is read again later
       and printed piece by piece. Each chunk of the sequence is validated and
       its length is added to the running total.
    2. The title, the header (read again here if it is bigger than one chunk)
       and the length are printed.
    3. The transcription. The sequence is read backwards in chunks. Each chunk
       is complemented into RNA and reversed, so the complete reverse
       complement is written in lines of ``LINE_WIDTH`` (80) characters. A
       line can be completed from several chunks.

    When there is no file argument, standard input is first copied to a
    temporary file, because the later passes need to read the data again. That
    file is always deleted before the function returns.

    Nothing is returned; the output goes to standard output.

    Raises:
        SystemExit: With an ``Error: ...`` message (exit status 1) if more than
            one argument is given; if there is no file argument and nothing
            is piped in; if the file is missing, is a directory or cannot be
            read; if it is not valid UTF-8; if it contains an invalid
            character or more than one record; if no sequence follows the
            header; or if the receiving end of the output pipe is closed.
    """

    #: Show the help text and exit if -h or --help is the only argument.
    if sys.argv[1:] in (['-h'], ['--help']):
        print(__doc__)
        sys.exit(0)

    length=0  # Total length of the sequence, found in pass 1.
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
        is_temp_file = True
    else:
        sys.exit('\nError: provide a FASTA file or pipe input.')

    try:
        try:
            # Pass 1: find the header, then validate the sequence and measure it.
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
                    sequence_header = 'Header not found'
                    fasta_file.seek(0)

                for sequence_chunk in read_sequence_chunks(fasta_file, CHUNK_SIZE):
                    validation_result = is_invalid_dna_sequence(sequence_chunk)
                    if validation_result == 'many genes':
                        sys.exit('\nError: multiple FASTA records detected.'
                                 '\nOnly one sequence per file is supported.')
                    if validation_result:
                        sys.exit('\nError: invalid DNA sequence.'
                                 '\nOnly A, T, G, C and the IUPAC ambiguity codes '
                                 '(R, Y, S, W, K, M, B, D, H, V, N) are supported.')
                    length += len(sequence_chunk)

        except FileNotFoundError:
            sys.exit(f'\nError: File not found: "{file_path}".'
                     '\nCheck that the file path is correct.')
        except IsADirectoryError:
            sys.exit(f'\nError: "{file_path}" is a directory, not a file.'
                     '\nProvide the path to a FASTA file.')
        except PermissionError:
            sys.exit(f'\nError: cannot read "{file_path}".'
                     '\nCheck that you have permission to access the file.')

        if not length:
            sys.exit('\nError: invalid FASTA file.'
                     '\nNo sequence was found after the header.')

        # Pass 2: print the title, the header and the length. A header longer
        # than one chunk is read again here and printed piece by piece, so it
        # is never held in memory in one go.
        print('\n' + '=' * LINE_WIDTH)
        print('DNA TO RNA TRANSCRIPTION'.center(LINE_WIDTH))
        print('=' * LINE_WIDTH)
        if header_is_bigger:
            with open(file_path) as fasta_file:
                fasta_file.seek(header_start)
                pending_header = ''
                is_first_chunk = True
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
                        print(pending_header[i:i + LINE_WIDTH])
                    pending_header = pending_header[full_lines_end:]
                    if has_new_line:
                        break
                if pending_header:
                    print(pending_header)
        else:
            sequence_header = sequence_header.strip().removeprefix('>')
            for i in range(0, len(sequence_header), LINE_WIDTH):
                print(sequence_header[i:i + LINE_WIDTH])

        print(f'Length: {length}')
        print('-' * LINE_WIDTH)

        # Pass 3: read backwards from the end of the noncoding DNA strand so
        # its RNA complement is emitted in 5' -> 3' order without loading the
        # full sequence into memory.
        with open(file_path, 'rb') as fasta_file:
            sequence_start = 0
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
                if len(data) > sequence_start:
                    pending_bases = ''
                    block_end = len(data)
                    while block_end > sequence_start:
                        block_start = max(sequence_start, block_end - CHUNK_SIZE)
                        block = data[block_start:block_end].decode('utf-8', errors='ignore').upper().replace('-', '').replace('\r', '')
                        block_end = block_start
                        block = ''.join(block.split())
                        pending_bases += transcribe(block)[::-1]
                        full_lines_end = len(pending_bases) - len(pending_bases) % LINE_WIDTH
                        for i in range(0, full_lines_end, LINE_WIDTH):
                            print(pending_bases[i:i + LINE_WIDTH])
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
