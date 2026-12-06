# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.
#
# Copyright © 2026 BrayanHernandez012

"""Integration tests for sylgen.

Every test starts the real launcher in a child process, so the Bash code, the
embedded Python helpers and the scripts are exercised together.
"""

import sys
import os
import shutil
import signal
import subprocess
import time
import unittest
from .helpers import (
    BASH, SYLGEN, POSIX, PROJECT_ROOT, TIMEOUT, IntegrationTestCase,
    fasta_text, live_processes_in_group, popen_extras, random_sequence,
    reverse_complement_lines, run_on_terminal, header_lines, transcription_lines,
)


# Show the help text and exit if -h or --help is the only argument.
if sys.argv[1:] in (['-h'], ['--help']):
    print(__doc__)
    sys.exit(0)

DNA_FASTA='>seq1 test\nATGCNATGC\n'
RNA_FASTA='>rna1 test\nAUGCNAUGC\n'
# Reverse-complement of ATGCNATGC: DNA is GCATNGCAT and RNA is GCAUNGCAU.
DNA_REVERSE_COMPLEMENT='GCATNGCAT'
RNA_REVERSE_COMPLEMENT='GCAUNGCAU'
TRANSCRIBED='GCAUNGCAU'


@unittest.skipUnless(BASH, 'bash is required to run sylgen')
class LauncherModesTest(IntegrationTestCase):

    def test_dna_analysis_mode(self):
        sample = self.write('sample.fasta', DNA_FASTA)
        result = self.launcher('--dna-analysis', sample)
        self.assertExit(result)
        self.assertIn('DNA SEQUENCE ANALYSIS', result.out)
        self.assertEqual(reverse_complement_lines(result.out), [DNA_REVERSE_COMPLEMENT])

    def test_rna_analysis_mode(self):
        sample = self.write('sample.fasta', RNA_FASTA)
        result = self.launcher('--rna-analysis', sample)
        self.assertExit(result)
        self.assertIn('RNA SEQUENCE ANALYSIS', result.out)
        self.assertEqual(reverse_complement_lines(result.out), [RNA_REVERSE_COMPLEMENT])

    def test_transcription_mode(self):
        sample = self.write('sample.fasta', DNA_FASTA)
        result = self.launcher('--transcription', sample)
        self.assertExit(result)
        self.assertIn('DNA TO RNA TRANSCRIPTION', result.out)
        self.assertEqual(transcription_lines(result.out), [TRANSCRIBED])

    def test_relative_path_is_resolved_from_the_callers_directory(self):
        self.write('sample.fasta', DNA_FASTA)
        result = self.launcher('--transcription', 'sample.fasta', cwd=self.data)
        self.assertExit(result)
        self.assertEqual(transcription_lines(result.out), [TRANSCRIBED])

    def test_path_with_spaces(self):
        sample = self.write('chromosome 5 copy.fasta', DNA_FASTA)
        result = self.launcher('--transcription', sample)
        self.assertExit(result)
        self.assertEqual(transcription_lines(result.out), [TRANSCRIBED])

    def test_tilde_is_expanded_to_the_home_directory(self):
        self.write('sample.fasta', DNA_FASTA)
        result = self.launcher('--transcription', '~/sample.fasta',
                               env=self.env(HOME=str(self.data)))
        self.assertExit(result)
        self.assertEqual(transcription_lines(result.out), [TRANSCRIBED])

    def test_file_name_that_starts_with_two_dashes(self):
        self.write('--sample.fasta', DNA_FASTA)
        with self.subTest('explicit mode and ./ prefix'):
            result = self.launcher('--transcription', './--sample.fasta')
            self.assertExit(result)
            self.assertEqual(transcription_lines(result.out), [TRANSCRIBED])
        with self.subTest('lone existing file, then the menu'):
            result = self.launcher('--sample.fasta', stdin='3\n')
            self.assertExit(result)
            self.assertEqual(transcription_lines(result.out), [TRANSCRIBED])

    def test_decoy_scripts_in_the_current_directory_are_ignored(self):
        decoy = self.data / 'scripts'
        decoy.mkdir()
        (decoy / 'transcription.py').write_text('print("DECOY")\n')
        sample = self.write('sample.fasta', DNA_FASTA)
        result = self.launcher('--transcription', sample, cwd=self.data)
        self.assertExit(result)
        self.assertNotIn('DECOY', result.out)
        self.assertIn('DNA TO RNA TRANSCRIPTION', result.out)

@unittest.skipUnless(BASH, 'bash is required to run sylgen')
class LauncherRejectedInputTest(IntegrationTestCase):

    def test_rejected_invocations(self):
        sample = self.write('sample.fasta', DNA_FASTA)
        cases={
            'too many arguments':
                (['--dna-analysis', sample, 'extra'], 'too many arguments'),
            'first argument is not a mode':
                (['--bogus', sample], 'first argument must be'),
            'unknown option instead of a file':
                (['--bogus'], 'neither a valid mode nor an existing file'),
            'empty path':
                (['--dna-analysis', ''], 'path is empty'),
            'line break in the path':
                (['--dna-analysis', 'a\nb.fasta'], 'control characters'),
            'tab in the path':
                (['--dna-analysis', 'a\tb.fasta'], 'control characters'),
            'another user\'s home':
                (['--dna-analysis', '~someone/x.fasta'], 'expansion of ~user is not supported'),
            'dash is not stdin':
                (['--dna-analysis', '-'], "there is no file named '-'"),
        }
        for name, (args, message) in cases.items():
            with self.subTest(name):
                self.assertFailure(self.launcher(*args), message)

    def test_missing_file(self):
        result = self.launcher('--transcription', self.data / 'missing.fasta')
        self.assertFailure(result, 'File not found')

    def test_directory(self):
        result = self.launcher('--transcription', self.data)
        self.assertFailure(result, 'is a directory')

    @unittest.skipUnless(POSIX, 'FIFOs need POSIX')
    def test_fifo_is_not_a_regular_file(self):
        fifo = self.data / 'pipe'
        os.mkfifo(fifo)
        self.assertFailure(self.launcher('--transcription', fifo), 'not a regular file')

    def test_invalid_sequence_status_is_propagated(self):
        sample = self.write('bad.fasta', '>bad\nATGX\n')
        self.assertFailure(self.launcher('--dna-analysis', sample), 'invalid DNA sequence')

@unittest.skipUnless(BASH, 'bash is required to run sylgen')
class LauncherInteractiveTest(IntegrationTestCase):
    """The menu and the prompts, with stdin that is not a terminal."""

    def test_menu_choices(self):
        dna = self.write('dna.fasta', DNA_FASTA)
        rna = self.write('rna.fasta', RNA_FASTA)
        cases=(('1', dna, 'DNA SEQUENCE ANALYSIS'),
                 ('2', rna, 'RNA SEQUENCE ANALYSIS'),
                 ('3', dna, 'DNA TO RNA TRANSCRIPTION'),)
        for option, path, title in cases:
            with self.subTest(option=option):
                result = self.launcher(stdin=f'{option}\n{path}\n')
                self.assertExit(result)
                self.assertIn('Tools for plant nuclear sequences', result.out)
                self.assertIn(title, result.out)

    def test_menu_tolerates_crlf_and_surrounding_spaces(self):
        sample = self.write('sample.fasta', DNA_FASTA)
        result = self.launcher(stdin=f'  3 \r\n{sample}\r\n')
        self.assertExit(result)
        self.assertEqual(transcription_lines(result.out), [TRANSCRIBED])

    def test_path_with_spaces_typed_at_the_prompt(self):
        sample = self.write('my sequence.fasta', DNA_FASTA)
        result = self.launcher(stdin=f'3\n{sample}\n')
        self.assertExit(result)
        self.assertEqual(transcription_lines(result.out), [TRANSCRIBED])

    def test_single_file_argument_then_menu(self):
        sample = self.write('sample.fasta', DNA_FASTA)
        result = self.launcher(sample, stdin='3\n')
        self.assertExit(result)
        self.assertEqual(transcription_lines(result.out), [TRANSCRIBED])

    def test_invalid_menu_option(self):
        self.assertFailure(self.launcher(stdin='9\n'), 'invalid option')

    def test_no_input_at_the_menu(self):
        self.assertFailure(self.launcher(stdin=''), 'no option was received')

    def test_no_input_at_the_path_prompt(self):
        self.assertFailure(self.launcher(stdin='3\n'), 'no path was received')

    def test_empty_path_at_the_prompt(self):
        self.assertFailure(self.launcher(stdin='3\n\n'), 'path is empty')

    def test_nul_byte_in_the_path(self):
        result = self.launcher(stdin=b'3\nbad\x00path\n')
        self.assertFailure(result, 'NUL byte')

    def test_overlong_input_line(self):
        result = self.launcher(stdin=b'3\n' + b'a' * 20000 + b'\n')
        self.assertFailure(result, '16 KiB')

    def test_mode_without_path_reads_the_fasta_from_stdin(self):
        result = self.launcher('--transcription', stdin=DNA_FASTA)
        self.assertExit(result)
        self.assertEqual(transcription_lines(result.out), [TRANSCRIBED])

    def test_large_fasta_on_stdin_is_not_truncated(self):
        sequence = random_sequence(50_000, 'ATGC', seed=3)
        result = self.launcher('--transcription', stdin=fasta_text('big', sequence, 70))
        self.assertExit(result)
        self.assertEqual(len(''.join(transcription_lines(result.out))), 50_000)

    def test_mode_with_empty_stdin(self):
        self.assertFailure(self.launcher('--transcription', stdin=''), 'no content was received')

    def test_no_prompts_are_printed_when_stdin_is_not_a_terminal(self):
        sample = self.write('sample.fasta', DNA_FASTA)
        result = self.launcher(stdin=f'3\n{sample}\n')
        self.assertExit(result)
        self.assertNotIn('Choose an option', result.err)

    @unittest.skipUnless(POSIX, 'needs a pseudo-terminal')
    def test_prompts_are_shown_on_a_terminal(self):
        sample = self.write('sample.fasta', DNA_FASTA)
        result = run_on_terminal([BASH, SYLGEN], f'3\n{sample}\n'.encode(),
                                 cwd=self.data, env=self.env())
        self.assertExit(result)
        self.assertIn('Choose an option: ', result.err)
        self.assertIn('Enter the path to the FASTA file: ', result.err)
        self.assertEqual(transcription_lines(result.out), [TRANSCRIBED])

    @unittest.skipUnless(POSIX, 'needs a pseudo-terminal')
    def test_mode_on_a_terminal_asks_for_the_path(self):
        sample = self.write('sample.fasta', DNA_FASTA)
        result = run_on_terminal([BASH, SYLGEN, '--transcription'], f'{sample}\n'.encode(),
                                 cwd=self.data, env=self.env())
        self.assertExit(result)
        self.assertIn('Enter the path to the FASTA file: ', result.err)
        self.assertNotIn('Choose an option', result.err)
        self.assertEqual(transcription_lines(result.out), [TRANSCRIBED])

@unittest.skipUnless(BASH, 'bash is required to run sylgen')
class LauncherEnvironmentTest(IntegrationTestCase):

    def test_missing_tmpdir_when_reading_stdin(self):
        env = self.env(TMPDIR=str(self.work / 'does-not-exist'))
        result = self.launcher('--transcription', stdin=DNA_FASTA, env=env)
        self.assertFailure(result, 'TMPDIR does not point to an existing directory')

    def test_missing_tmpdir_at_the_menu(self):
        env = self.env(TMPDIR=str(self.work / 'does-not-exist'))
        result = self.launcher(stdin='3\n', env=env)
        self.assertFailure(result, 'TMPDIR does not point to an existing directory')

    def test_python_missing_from_path(self):
        sample = self.write('sample.fasta', DNA_FASTA)
        empty = self.work / 'empty'
        empty.mkdir()
        result = self.launcher('--transcription', sample, env=self.env(PATH=str(empty)))
        self.assertFailure(result, 'python3 could not be found in PATH')

    def test_refuses_to_run_without_bash(self):
        sh = shutil.which('sh')
        if not sh:
            self.skipTest('no sh available')
        if self.run_command([sh, '-c', 'printf %s "${BASH_VERSION:-}"']).out:
            self.skipTest('sh is Bash on this system')
        sample = self.write('sample.fasta', DNA_FASTA)
        result = self.run_command([sh, SYLGEN, '--transcription', sample])
        self.assertFailure(result, 'sylgen requires Bash', status=2)

    def test_non_ascii_header_survives_the_c_locale(self):
        header='Arabidopsis thaliana — cromosoma ñ ü ß'
        sample = self.write('sample.fasta', fasta_text(header, 'ATGC'))
        result = self.launcher('--transcription', sample, env=self.env(LC_ALL='C', LANG='C'))
        self.assertExit(result)
        self.assertEqual(header_lines(result.out), [header])

    def test_closed_output_pipe_is_reported(self):
        big = self.write('big.fasta', fasta_text('big', random_sequence(300_000, 'ATGC', 1), 70))
        process = subprocess.Popen(
            [str(BASH), str(SYLGEN), '--transcription', str(big)],
            stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            cwd=self.data, env=self.env(), **popen_extras())
        self.addCleanup(process.kill)
        process.stdout.read(100)
        process.stdout.close()  # like `sylgen ... | head -c 100`
        error = process.stderr.read().decode()
        process.wait(timeout=TIMEOUT)
        process.stderr.close()
        self.assertEqual(process.returncode, 1, error)
        self.assertIn('closed the pipe', error)

    @unittest.skipUnless(os.path.exists('/dev/full'), '/dev/full is Linux-only')
    def test_full_output_destination_is_reported(self):
        sample = self.write('sample.fasta', DNA_FASTA)
        with open('/dev/full', 'wb') as full:
            completed = subprocess.run(
                [str(BASH), str(SYLGEN), '--transcription', str(sample)],
                stdin=subprocess.DEVNULL, stdout=full, stderr=subprocess.PIPE,
                cwd=self.data, env=self.env(), timeout=TIMEOUT, **popen_extras())
        self.assertEqual(completed.returncode, 1, completed.stderr.decode())
        self.assertIn('output destination is full', completed.stderr.decode())

@unittest.skipUnless(BASH and POSIX, 'bash and symbolic links are required')
class LauncherLocationTest(IntegrationTestCase):
    """The launcher must find its scripts however it is invoked."""

    def setUp(self):
        super().setUp()
        self.home = self.work / 'installed'
        self.home.mkdir()
        shutil.copy(SYLGEN, self.home / 'sylgen')
        (self.home / 'sylgen').chmod(0o755)
        for folder in ('scripts', 'core'):
            shutil.copytree(PROJECT_ROOT / folder, self.home / folder,
                            ignore=shutil.ignore_patterns('__pycache__'))
        self.sample = self.write('sample.fasta', DNA_FASTA)

    def assertTranscribed(self, result):
        self.assertExit(result)
        self.assertEqual(transcription_lines(result.out), [TRANSCRIBED])

    def test_absolute_symlink(self):
        (self.work / 'bin').mkdir()
        link = self.work / 'bin' / 'plant-tools'
        link.symlink_to(self.home / 'sylgen')
        self.assertTranscribed(self.run_command(
            [BASH, link, '--transcription', self.sample], cwd=self.data))

    def test_chain_of_relative_symlinks(self):
        (self.work / 'bin').mkdir()
        (self.work / 'links').mkdir()
        (self.work / 'links' / 'second').symlink_to('../installed/sylgen')
        (self.work / 'bin' / 'first').symlink_to('../links/second')
        self.assertTranscribed(self.run_command(
            [BASH, self.work / 'bin' / 'first', '--transcription', self.sample], cwd=self.data))

    def test_found_through_path(self):
        env = self.env(PATH=f'{self.home}{os.pathsep}{os.environ["PATH"]}')
        self.assertTranscribed(self.run_command(
            [BASH, 'sylgen', '--transcription', self.sample], cwd=self.data, env=env))

@unittest.skipUnless(BASH and POSIX, 'bash and POSIX signals are required')
class LauncherSignalTest(IntegrationTestCase):
    """Interrupting the launcher must stop its children and delete its temp files."""

    SIGNALS=((signal.SIGHUP, 129, 'HUP'), (signal.SIGINT, 130, 'INT'),
               (signal.SIGQUIT, 131, 'QUIT'), (signal.SIGTERM, 143, 'TERM'),)
    SCENARIOS={
        'waiting for a FASTA on stdin': (['--transcription'], 'plant-sequence-*.fasta'),
        'waiting at the menu': ([], 'plant-input-*.tmp'),
    }

    def stop(self, process):
        if process.poll() is None:
            os.killpg(process.pid, signal.SIGKILL)
            process.wait()
        for stream in (process.stdin, process.stdout, process.stderr):
            if stream and not stream.closed:
                stream.close()

    def start_waiting_launcher(self, args, temp_pattern):
        process = subprocess.Popen(
            [str(BASH), str(SYLGEN), *args], stdin=subprocess.PIPE,
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, cwd=self.data,
            env=self.env(), start_new_session=True, **popen_extras())
        self.addCleanup(self.stop, process)
        deadline = time.monotonic() + 15
        while not list(self.tmp.glob(temp_pattern)):
            if process.poll() is not None:
                self.fail('the launcher exited before it was interrupted')
            if time.monotonic() > deadline:
                self.fail('the launcher never created its temporary file')
            time.sleep(0.02)
        if os.path.isdir('/proc'):  # wait for the worker process as well
            while len(live_processes_in_group(process.pid)) < 2 and time.monotonic() < deadline:
                time.sleep(0.02)
        else:
            time.sleep(0.3)
        return process

    def test_signals_stop_the_workers_and_remove_temporary_files(self):
        for scenario, (args, pattern) in self.SCENARIOS.items():
            for number, status, name in self.SIGNALS:
                with self.subTest(scenario=scenario, signal=name):
                    process = self.start_waiting_launcher(args, pattern)
                    process.send_signal(number)
                    _out, err = process.communicate(timeout=TIMEOUT)
                    err = err.decode()
                    self.assertEqual(process.returncode, status, err)
                    self.assertIn(f'interrupted by the {name} signal', err)
                    self.assertNoTemporaryFilesLeft()
                    if os.path.isdir('/proc'):
                        self.assertEqual(live_processes_in_group(process.pid), [],
                                         'a worker process was left running')




if __name__ == '__main__':
    unittest.main()
