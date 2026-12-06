# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.
#
# Copyright © 2026 BrayanHernandez012

"""Integration tests for scripts/dna_analysis.py, rna_analysis.py and transcription.py.

The scripts run as real child processes (``python -m scripts.<name>``) on real
files, the same way the launcher starts them. The three scripts share a lot of
behaviour (reading FASTA, headers, error messages), so those checks live in
``CommonScriptBehaviour`` and are mixed into one test case per script.
"""

import os
import random
import sys
import unittest
from .helpers import (
    AMBIGUITY_CODES, BOUNDARY_LENGTHS, DNA_BASES, EXAMPLES, PROJECT_ROOT, RNA_BASES,
    IntegrationTestCase, fasta_text, header_lines, read_reference, random_sequence,
    reported_length, run_on_terminal, table_row, percentage, transcribe,
    transcription_lines, wrap,
)


# Show the help text and exit if -h or --help is the only argument.
if sys.argv[1:] in (['-h'], ['--help']):
    print(__doc__)
    sys.exit(0)

# Valid for all three scripts: no T and no U.
SHARED_SEQUENCE='ACGGCAACGG'

HEADER_ALPHABET='abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789|:._'


class CommonScriptBehaviour:
    """Checks that apply to all three scripts."""

    script_name=None
    title=None
    rna=False
    invalid_sequences=()
    invalid_message=None

    @property
    def alphabet(self):
        return (RNA_BASES if self.rna else DNA_BASES) + AMBIGUITY_CODES

    def run_script(self, *args, stdin=None):
        return self.script(self.script_name, *args, stdin=stdin)

    def valid_file(self, name='valid.fasta', header='valid sequence', length=200):
        sequence = random_sequence(length, self.alphabet, seed=length)
        return self.write(name, fasta_text(header, sequence)), sequence

    # -- errors -----------------------------------------------------------

    def test_file_not_found(self):
        result = self.run_script(self.data / 'missing.fasta')
        self.assertFailure(result, 'File not found')

    def test_directory_instead_of_file(self):
        self.assertFailure(self.run_script(self.data), 'is a directory')

    def test_more_than_one_argument(self):
        path, _ = self.valid_file()
        self.assertFailure(self.run_script(path, path), 'expected exactly one input file')

    @unittest.skipIf(not hasattr(os, 'geteuid') or os.geteuid() == 0,
                     'root can read any file')
    def test_unreadable_file(self):
        path, _ = self.valid_file()
        path.chmod(0)
        self.addCleanup(path.chmod, 0o600)
        self.assertFailure(self.run_script(path), 'cannot read')

    def test_empty_file(self):
        self.assertFailure(self.run_script(self.write('empty.fasta', '')),
                           'invalid FASTA file')

    def test_header_without_sequence(self):
        path = self.write('header-only.fasta', '>only a header\n\n\n')
        self.assertFailure(self.run_script(path), 'No sequence was found after the header')

    def test_multiple_records(self):
        text = fasta_text('first', SHARED_SEQUENCE) + fasta_text('second', SHARED_SEQUENCE)
        result = self.run_script(self.write('two.fasta', text))
        self.assertFailure(result, 'multiple FASTA records')

    def test_invalid_characters(self):
        for sequence in self.invalid_sequences:
            with self.subTest(sequence=sequence):
                path = self.write('invalid.fasta', fasta_text('invalid', sequence))
                self.assertFailure(self.run_script(path), self.invalid_message)

    def test_file_that_is_not_utf8(self):
        path = self.write('latin1.fasta', b'>caf\xe9 \xff\xfe\n' + SHARED_SEQUENCE.encode() + b'\n')
        self.assertFailure(self.run_script(path), 'not valid UTF-8')

    # -- input sources ----------------------------------------------------

    def test_fasta_can_be_piped_on_stdin(self):
        path, _ = self.valid_file()
        from_file = self.run_script(path)
        from_stdin = self.run_script(stdin=path.read_bytes())
        self.assertExit(from_file)
        self.assertExit(from_stdin)
        self.assertEqual(from_stdin.out, from_file.out)

    def test_empty_stdin(self):
        self.assertFailure(self.run_script(stdin=''), 'invalid FASTA file')

    @unittest.skipUnless(os.name == 'posix', 'needs a pseudo-terminal')
    def test_no_argument_and_no_pipe(self):
        env = self.env(PYTHONUTF8='1', PYTHONIOENCODING='utf-8')
        result = run_on_terminal([sys.executable, '-m', f'scripts.{self.script_name}'], b'',
                                 cwd=PROJECT_ROOT, env=env)
        self.assertFailure(result, 'provide a FASTA file or pipe input')

    # -- headers and formatting -------------------------------------------

    def test_title_and_header(self):
        path, _ = self.valid_file(header='NC_000001.1 test header')
        result = self.run_script(path)
        self.assertExit(result)
        self.assertIn(self.title, result.out)
        self.assertEqual(header_lines(result.out), ['NC_000001.1 test header'])

    def test_missing_header(self):
        path = self.write('no-header.fasta', fasta_text(None, SHARED_SEQUENCE))
        result = self.run_script(path)
        self.assertExit(result)
        self.assertEqual(header_lines(result.out), ['Header not found'])

    def test_long_headers_are_wrapped_at_80_columns(self):
        # Around 4095 the header no longer fits in one internal read.
        for length in (1, 79, 80, 81, 200, 4093, 4094, 4095, 4096, 4097, 9000):
            with self.subTest(header_length=length):
                header = random_sequence(length, HEADER_ALPHABET, seed=length)
                path = self.write('long-header.fasta', fasta_text(header, SHARED_SEQUENCE))
                result = self.run_script(path)
                self.assertExit(result)
                self.assertLinesEqual(header_lines(result.out), wrap(header))

    def test_messy_formatting_gives_the_same_report_as_clean_formatting(self):
        sequence = random_sequence(1000, self.alphabet, seed=11)
        clean = self.write('clean.fasta', fasta_text('messy test', sequence, width=70))

        rng = random.Random(7)
        pieces, position=[], 0
        while position < len(sequence):
            piece = sequence[position:position + rng.randint(1, 90)]
            position += len(piece)
            piece = ''.join(c.lower() if rng.random() < 0.5 else c for c in piece)
            if rng.random() < 0.3:  # an alignment gap in the middle
                piece = piece[:len(piece) // 2] + '-' + piece[len(piece) // 2:]
            pieces.append(' ' * rng.randint(0, 3) + piece + ' ' * rng.randint(0, 3))
            if rng.random() < 0.2:
                pieces.append('')
        messy = self.write('messy.fasta',
                           '\r\n\r\n>messy test\r\n' + '\r\n'.join(pieces) + '\r\n\r\n')

        expected = self.run_script(clean)
        actual = self.run_script(messy)
        self.assertExit(expected)
        self.assertExit(actual)
        self.assertEqual(actual.out, expected.out)

class DnaAnalysisScriptTest(CommonScriptBehaviour, IntegrationTestCase):
    script_name='dna_analysis'
    title='DNA SEQUENCE ANALYSIS'
    invalid_sequences=('ATGCX', 'AUGC', 'ATG1C', 'ATG*C', 'ATG C!')
    invalid_message='invalid DNA sequence'

    def test_plain_sequence(self):
        result = self.run_script(self.write('plain.fasta', '>plain test\nAAAATTTGGC\n'))
        self.assertExit(result)
        self.assertEqual(header_lines(result.out), ['plain test'])
        self.assertIn('Length: 10 bases', result.out)
        self.assertEqual(table_row(result.out, 'Adenine (A)'), (4, 40.0))
        self.assertEqual(table_row(result.out, 'Thymine (T)'), (3, 30.0))
        self.assertEqual(table_row(result.out, 'Guanine (G)'), (2, 20.0))
        self.assertEqual(table_row(result.out, 'Cytosine (C)'), (1, 10.0))
        self.assertEqual(percentage(result.out, 'AT content'), 70.0)
        self.assertEqual(percentage(result.out, 'GC content'), 30.0)
        self.assertNotIn('AMBIGUOUS', result.out)
        self.assertNotIn('Known bases', result.out)
        # Reverse of AAAATTTGGC is CGGTTTAAAA; its complement is GCCAAATTTT.
        self.assertEqual(result.out.split('REVERSE COMPLEMENT\n')[1].split('\n')[0], 'GCCAAATTTT')
        self.assertComposition(result.out, 'AAAATTTGGC')

    def test_ambiguity_codes(self):
        result = self.run_script(self.write('ambiguous.fasta', '>ambiguous\nAAATGCSN\n'))
        self.assertExit(result)
        self.assertIn('Length: 8 bases', result.out)
        self.assertIn('Known bases: 6 bases (75.00%)', result.out)
        self.assertIn('Ambiguous bases: 2 bases (25.00%)', result.out)
        self.assertEqual(table_row(result.out, 'Adenine (A)'), (3, 50.0))
        self.assertEqual(table_row(result.out, 'Strong (S)'), (1, 12.5))
        self.assertEqual(table_row(result.out, 'Any base (N)'), (1, 12.5))
        # S counts as G/C: AT = 4/7 and GC = 3/7 of known bases plus S.
        self.assertAlmostEqual(percentage(result.out, 'AT content'), 57.14, places=2)
        self.assertAlmostEqual(percentage(result.out, 'GC content'), 42.86, places=2)
        # Reverse of AAATGCSN is NSCGTAAA; its complement is NSGCATTT.
        self.assertEqual(result.out.split('REVERSE COMPLEMENT\n')[1].split('\n')[0], 'NSGCATTT')
        self.assertComposition(result.out, 'AAATGCSN')

    def test_every_iupac_code(self):
        sequence = 'ATGC' + 'RYSWKMBDHVN'
        result = self.run_script(self.write('iupac.fasta', fasta_text('iupac', sequence)))
        self.assertExit(result)
        self.assertComposition(result.out, sequence)
        self.assertReverseComplement(result.out, sequence)

    def test_sequence_with_only_ambiguity_codes(self):
        result = self.run_script(self.write('only-n.fasta', '>only n\nNNNN\n'))
        self.assertExit(result)
        self.assertIn('Known bases: 0 bases (0.00%)', result.out)
        self.assertIn('Ambiguous bases: 4 bases (100.00%)', result.out)
        self.assertComposition(result.out, 'NNNN')

    def test_single_base(self):
        result = self.run_script(self.write('one.fasta', '>one\nA\n'))
        self.assertExit(result)
        self.assertIn('Length: 1 base\n', result.out)
        self.assertComposition(result.out, 'A')

    def test_thousands_separators(self):
        sequence = random_sequence(12345, DNA_BASES, seed=5)
        result = self.run_script(self.write('long.fasta', fasta_text('long', sequence)))
        self.assertExit(result)
        self.assertIn('Length: 12,345 bases', result.out)
        self.assertEqual(reported_length(result.out), 12345)

    def test_sequences_around_chunk_and_line_boundaries(self):
        for length in BOUNDARY_LENGTHS:
            with self.subTest(length=length):
                sequence = random_sequence(length, DNA_BASES + 'N', seed=length)
                result = self.run_script(self.write('boundary.fasta', fasta_text('boundary', sequence, 70)))
                self.assertExit(result)
                self.assertComposition(result.out, sequence)
                self.assertReverseComplement(result.out, sequence)

class RnaAnalysisScriptTest(CommonScriptBehaviour, IntegrationTestCase):
    script_name='rna_analysis'
    title='RNA SEQUENCE ANALYSIS'
    rna=True
    invalid_sequences=('AUGCX', 'ATGC', 'AUG1C', 'AUG*C', 'AUG C!')
    invalid_message='invalid RNA sequence'

    def test_plain_sequence(self):
        result = self.run_script(self.write('plain.fasta', '>plain test\nAAAAUUUGGC\n'))
        self.assertExit(result)
        self.assertEqual(header_lines(result.out), ['plain test'])
        self.assertIn('Length: 10 bases', result.out)
        self.assertEqual(table_row(result.out, 'Adenine (A)'), (4, 40.0))
        self.assertEqual(table_row(result.out, 'Uracil (U)'), (3, 30.0))
        self.assertEqual(table_row(result.out, 'Guanine (G)'), (2, 20.0))
        self.assertEqual(table_row(result.out, 'Cytosine (C)'), (1, 10.0))
        self.assertEqual(percentage(result.out, 'AU content'), 70.0)
        self.assertEqual(percentage(result.out, 'GC content'), 30.0)
        self.assertNotIn('AMBIGUOUS', result.out)
        # Reverse of AAAAUUUGGC is CGGUUUAAAA; its complement is GCCAAAUUUU.
        self.assertEqual(result.out.split('REVERSE COMPLEMENT\n')[1].split('\n')[0], 'GCCAAAUUUU')
        self.assertComposition(result.out, 'AAAAUUUGGC', rna=True)

    def test_ambiguity_codes(self):
        result = self.run_script(self.write('ambiguous.fasta', '>ambiguous\nAAAUGCSN\n'))
        self.assertExit(result)
        self.assertIn('Known bases: 6 bases (75.00%)', result.out)
        self.assertIn('Ambiguous bases: 2 bases (25.00%)', result.out)
        self.assertEqual(table_row(result.out, 'Uracil (U)'), (1, 16.67))
        self.assertAlmostEqual(percentage(result.out, 'AU content'), 57.14, places=2)
        self.assertAlmostEqual(percentage(result.out, 'GC content'), 42.86, places=2)
        # Reverse of AAAUGCSN is NSCGUAAA; its complement is NSGCAUUU.
        self.assertEqual(result.out.split('REVERSE COMPLEMENT\n')[1].split('\n')[0], 'NSGCAUUU')
        self.assertComposition(result.out, 'AAAUGCSN', rna=True)

    def test_every_iupac_code(self):
        sequence = 'AUGC' + 'RYSWKMBDHVN'
        result = self.run_script(self.write('iupac.fasta', fasta_text('iupac', sequence)))
        self.assertExit(result)
        self.assertComposition(result.out, sequence, rna=True)
        self.assertReverseComplement(result.out, sequence, rna=True)

    def test_sequences_around_chunk_and_line_boundaries(self):
        for length in BOUNDARY_LENGTHS:
            with self.subTest(length=length):
                sequence = random_sequence(length, RNA_BASES + 'N', seed=length)
                result = self.run_script(self.write('boundary.fasta', fasta_text('boundary', sequence, 70)))
                self.assertExit(result)
                self.assertComposition(result.out, sequence, rna=True)
                self.assertReverseComplement(result.out, sequence, rna=True)

class TranscriptionScriptTest(CommonScriptBehaviour, IntegrationTestCase):
    script_name='transcription'
    title='DNA TO RNA TRANSCRIPTION'
    invalid_sequences=('ATGCX', 'AUGC', 'ATG1C', 'ATG*C', 'ATG C!')
    invalid_message='invalid DNA sequence'

    def test_emits_the_reverse_complement_of_the_unit_test_vector(self):
        dna='GTSCATGTATTTGGAGTWTGGYTTCCTCATAYTTATGGTTATCTGGTTACCGCCACATCAHCATTATCNT'
        rna='ANGAUAAUGDUGAUGUGGCGGUAACCAGAUAACCAUAARUAUGAGGAARCCAWACUCCAAAUACAUGSAC'
        result = self.run_script(self.write('vector.fasta', fasta_text('vector', dna)))
        self.assertExit(result)
        self.assertEqual(reported_length(result.out), len(dna))
        self.assertLinesEqual(transcription_lines(result.out), wrap(rna))

    def test_every_iupac_code(self):
        # Complement each base, then reverse the order; S, W and N pair with themselves.
        result = self.run_script(self.write('iupac.fasta', '>iupac\nATGCRYSWKMBDHVN\n'))
        self.assertExit(result)
        self.assertLinesEqual(transcription_lines(result.out), ['NBDHVKMWSRYGCAU'])

    def test_lowercase_input_is_transcribed_as_uppercase(self):
        result = self.run_script(self.write('lower.fasta', '>lower\natgcn\n'))
        self.assertExit(result)
        self.assertLinesEqual(transcription_lines(result.out), ['NGCAU'])

    def test_sequences_around_chunk_and_line_boundaries(self):
        for length in BOUNDARY_LENGTHS + (80 * 100, 80 * 100 + 1):
            with self.subTest(length=length):
                sequence = random_sequence(length, DNA_BASES + AMBIGUITY_CODES, seed=length)
                result = self.run_script(self.write('boundary.fasta', fasta_text('boundary', sequence, 70)))
                self.assertExit(result)
                self.assertEqual(reported_length(result.out), length)
                # Comparing the whole list also catches a stray blank line when the
                # length is an exact multiple of 80.
                self.assertLinesEqual(transcription_lines(result.out), wrap(transcribe(sequence)))

class ExampleFilesTest(IntegrationTestCase):
    """Smoke tests on the real files shipped in examples/.

    The expected values come from ``read_reference``, a separate and much
    simpler FASTA reader, not from the scripts.
    """

    DNA_EXAMPLES=('DNA_AC007323.fasta',
                    'DNA_AT1G65900.fasta',
                    'DNA_AT5G10140.fasta',)
    RNA_EXAMPLES=('mRNA_AT1G76400.fasta',
                    'mRNA_AY087000.fasta',
                    'mRNA_SEC1A.fasta',)

    def assertHeader(self, output, header):
        if header is None:
            self.assertEqual(header_lines(output), ['Header not found'])
        else:
            lines = header_lines(output)
            self.assertTrue(all(len(line) <= 80 for line in lines))
            joined = ''.join(lines).strip()
            # assertEqual would diff two huge strings character by character
            self.assertTrue(joined == header,
                            f'header differs: {len(joined)} characters printed, {len(header)} expected')

    def test_dna_analysis_of_the_dna_examples(self):
        for name in self.DNA_EXAMPLES:
            with self.subTest(example=name):
                header, sequence = read_reference(EXAMPLES / name)
                result = self.script('dna_analysis', EXAMPLES / name)
                self.assertExit(result)
                self.assertHeader(result.out, header)
                self.assertComposition(result.out, sequence)
                self.assertReverseComplement(result.out, sequence)

    def test_transcription_of_the_dna_examples(self):
        for name in self.DNA_EXAMPLES:
            with self.subTest(example=name):
                header, sequence = read_reference(EXAMPLES / name)
                result = self.script('transcription', EXAMPLES / name)
                self.assertExit(result)
                self.assertHeader(result.out, header)
                self.assertEqual(reported_length(result.out), len(sequence))
                self.assertLinesEqual(transcription_lines(result.out), wrap(transcribe(sequence)))

    def test_rna_analysis_of_the_rna_examples(self):
        for name in self.RNA_EXAMPLES:
            with self.subTest(example=name):
                header, sequence = read_reference(EXAMPLES / name)
                result = self.script('rna_analysis', EXAMPLES / name)
                self.assertExit(result)
                self.assertHeader(result.out, header)
                self.assertComposition(result.out, sequence, rna=True)
                self.assertReverseComplement(result.out, sequence, rna=True)

    def test_each_script_rejects_the_other_kind_of_sequence(self):
        for name in self.RNA_EXAMPLES:
            with self.subTest(script='dna_analysis', example=name):
                self.assertFailure(self.script('dna_analysis', EXAMPLES / name), 'invalid DNA sequence')
            with self.subTest(script='transcription', example=name):
                self.assertFailure(self.script('transcription', EXAMPLES / name), 'invalid DNA sequence')
        for name in self.DNA_EXAMPLES:
            with self.subTest(script='rna_analysis', example=name):
                self.assertFailure(self.script('rna_analysis', EXAMPLES / name), 'invalid RNA sequence')




if __name__ == '__main__':
    unittest.main()
