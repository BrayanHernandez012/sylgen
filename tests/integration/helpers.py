# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.
#
# Copyright © 2026 BrayanHernandez012

"""Helpers shared by the integration tests.

Only the standard library is used, so nothing has to be installed:
``subprocess`` runs the real launcher and scripts, ``tempfile`` gives every test
a private workspace, and ``pty`` fakes a terminal when the code asks
``isatty()``.

The expected values are never copied from the program's own output. They are
either written by hand in the tests or computed here by small reference
implementations (``reverse_complement``, ``transcribe``, ``read_reference``).
"""

import os
import random
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

try:
    import pty
except ImportError:
    pty=None


# Show the help text and exit if -h or --help is the only argument.
if sys.argv[1:] in (['-h'], ['--help']):
    print(__doc__)
    sys.exit(0)

PROJECT_ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = PROJECT_ROOT / 'examples'
SYLGEN = PROJECT_ROOT / 'sylgen'
BASH = shutil.which('bash')
POSIX = os.name == 'posix'

LINE_WIDTH=80
CHUNK_SIZE=4095
RULE = '=' * LINE_WIDTH
DASHES = '-' * LINE_WIDTH
TIMEOUT=60

# Lengths that straddle the 80-column line width and the internal 4095-base
# chunk size, where off-by-one mistakes usually hide.
BOUNDARY_LENGTHS=(1, 79, 80, 81, 160, 4094, 4095, 4096, 8190, 8191)

DNA_BASES='ATGC'
RNA_BASES='AUGC'
AMBIGUITY_CODES='RYSWKMBDHVN'

BASE_NAMES={'A': 'Adenine', 'T': 'Thymine', 'U': 'Uracil',
              'G': 'Guanine', 'C': 'Cytosine',}
AMBIGUITY_NAMES={'R': 'Purine', 'Y': 'Pyrimidine', 'S': 'Strong',
                   'W': 'Weak', 'K': 'Keto', 'M': 'Amino', 'B': 'Not A',
                   'D': 'Not C', 'H': 'Not G', 'V': 'Not T', 'N': 'Any base',}

# IUPAC complements: A-T, G-C, R-Y (purine/pyrimidine), K-M (keto/amino),
# B-V (not A / not T), D-H (not C / not G); S, W and N pair with themselves.
_IUPAC_PAIRS={'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G', 'R': 'Y', 'Y': 'R',
                'K': 'M', 'M': 'K', 'B': 'V', 'V': 'B', 'D': 'H', 'H': 'D',
                'S': 'S', 'W': 'W', 'N': 'N',}
_IUPAC_TABLE = str.maketrans(_IUPAC_PAIRS)


# --------------------------------------------------------------------------
# Reference implementations (the oracles)
# --------------------------------------------------------------------------

def complement(sequence, rna=False):
    if rna:
        return sequence.replace('U', 'T').translate(_IUPAC_TABLE).replace('T', 'U')
    return sequence.translate(_IUPAC_TABLE)

def reverse_complement(sequence, rna=False):
    return complement(sequence, rna)[::-1]

def transcribe(sequence):
    """Transcribe a noncoding DNA strand into RNA in 5' to 3' order."""
    return complement(sequence).replace('T', 'U')[::-1]

def wrap(text, width=LINE_WIDTH):
    return [text[i:i + width] for i in range(0, len(text), width)]

def random_sequence(length, alphabet, seed):
    return ''.join(random.Random(seed).choices(alphabet, k=length))

def fasta_text(header, sequence, width=60, newline='\n'):
    lines = [] if header is None else ['>' + header]
    lines += wrap(sequence, width)
    return newline.join(lines) + newline

def read_reference(path):
    """A deliberately simple FASTA reader used as an oracle.

    Returns ``(header, sequence)``; ``header`` is ``None`` when there is none.
    """
    lines = Path(path).read_text(encoding='utf-8').splitlines()
    index=0
    while index < len(lines) and not lines[index].strip():
        index += 1
    header=None
    if index < len(lines) and lines[index].strip().startswith('>'):
        header = lines[index].strip()[1:].strip()
        index += 1
    sequence = ''.join(''.join(lines[index:]).split()).replace('-', '').upper()
    return header, sequence


# --------------------------------------------------------------------------
# Report parsing
# --------------------------------------------------------------------------

def _last_rule(lines):
    return len(lines) - 1 - lines[::-1].index(RULE)

def header_lines(output):
    """Lines printed for the FASTA header (between the title box and Length)."""
    lines = output.split('\n')
    start = [i for i, line in enumerate(lines) if line == RULE][1] + 1
    end = next(i for i in range(start, len(lines)) if lines[i].startswith('Length:'))
    return lines[start:end]

def reverse_complement_lines(output):
    lines = output.split('\n')
    return lines[lines.index('REVERSE COMPLEMENT') + 1:_last_rule(lines)]

def transcription_lines(output):
    lines = output.split('\n')
    return lines[lines.index(DASHES) + 1:_last_rule(lines)]

def reported_length(output):
    match = re.search(r'^Length: ([\d,]+)', output, re.M)
    if not match:
        raise AssertionError('no "Length:" line in the report:\n' + output)
    return int(match.group(1).replace(',', ''))

def table_row(output, label):
    """(count, percent) of the table row that starts with ``label``."""
    match = re.search(rf'^{re.escape(label)}\s+([\d,]+)\s+(\d+\.\d\d)%$', output, re.M)
    if not match:
        raise AssertionError(f'no table row for {label!r} in the report:\n{output}')
    return int(match.group(1).replace(',', '')), float(match.group(2))

def percentage(output, label):
    match = re.search(rf'^{re.escape(label)}: (\d+\.\d\d)%$', output, re.M)
    if not match:
        raise AssertionError(f'no {label!r} line in the report:\n{output}')
    return float(match.group(1))


# --------------------------------------------------------------------------
# Running programs
# --------------------------------------------------------------------------

def restore_default_signals():
    """Child processes must not inherit ignored signals (e.g. from nohup).

    Bash cannot trap a signal that was ignored when it started, which would
    make the signal tests meaningless.
    """
    for name in ('SIGINT', 'SIGQUIT', 'SIGHUP', 'SIGTERM'):
        signal.signal(getattr(signal, name), signal.SIG_DFL)

def popen_extras():
    return {'preexec_fn': restore_default_signals} if POSIX else {}

def live_processes_in_group(group_id):
    """PIDs still alive (not zombies) in a process group. Linux only."""
    alive=[]
    for entry in Path('/proc').iterdir():
        if not entry.name.isdigit():
            continue
        try:
            stat = (entry / 'stat').read_text()
        except OSError:
            continue
        state, _parent, process_group = stat.rsplit(')', 1)[1].split()[:3]
        if int(process_group) == group_id and state != 'Z':
            alive.append(int(entry.name))
    return alive

class Result:
    def __init__(self, returncode, stdout, stderr):
        self.returncode = returncode
        self.out = (stdout or b'').decode('utf-8', errors='replace')
        self.err = (stderr or b'').decode('utf-8', errors='replace')

    def describe(self):
        return (f'exit status {self.returncode}\n'
                f'--- stdout (last 1500 chars) ---\n{self.out[-1500:]}\n'
                f'--- stderr (last 1500 chars) ---\n{self.err[-1500:]}')

def run_on_terminal(args, typed, *, cwd, env):
    """Run ``args`` with a pseudo-terminal as stdin and ``typed`` as keystrokes."""
    master, slave = pty.openpty()
    try:
        process = subprocess.Popen(
            [str(arg) for arg in args], stdin=slave, stdout=subprocess.PIPE,
            stderr=subprocess.PIPE, cwd=cwd, env=env, **popen_extras())
    finally:
        os.close(slave)
    try:
        os.write(master, typed)
        out, err = process.communicate(timeout=TIMEOUT)
    finally:
        os.close(master)
        if process.poll() is None:
            process.kill()
            process.wait()
    return Result(process.returncode, out, err)


# --------------------------------------------------------------------------
# Base test case
# --------------------------------------------------------------------------

class IntegrationTestCase(unittest.TestCase):
    """Gives each test a private workspace and a private TMPDIR.

    After every test the private TMPDIR must be empty: the launcher and the
    scripts promise to clean up their temporary files, including on errors.
    """

    def setUp(self):
        workspace = tempfile.TemporaryDirectory(prefix='plant-tests-')
        self.addCleanup(workspace.cleanup)
        self.work = Path(workspace.name)
        self.tmp = self.work / 'tmp'
        self.data = self.work / 'data'
        self.tmp.mkdir()
        self.data.mkdir()
        self.addCleanup(self.assertNoTemporaryFilesLeft)  # runs before the workspace is deleted

    # -- fixtures and environment -----------------------------------------

    def write(self, name, content):
        path = self.data / name
        path.write_bytes(content if isinstance(content, bytes) else content.encode('utf-8'))
        return path

    def env(self, **overrides):
        env = dict(os.environ)
        for name in ('PYTHONPATH', 'PYTHONHOME', 'PYTHONUTF8', 'PYTHONIOENCODING'):
            env.pop(name, None)
        env['PYTHONDONTWRITEBYTECODE']='1'  # do not litter the project with __pycache__
        env['TMPDIR'] = str(self.tmp)
        env.update(overrides)
        return {key: value for key, value in env.items() if value is not None}

    def run_command(self, args, *, stdin=None, cwd=None, env=None):
        options={'cwd': cwd, 'env': env or self.env(), 'timeout': TIMEOUT,
                   'stdout': subprocess.PIPE, 'stderr': subprocess.PIPE,}
        if stdin is None:
            options['stdin'] = subprocess.DEVNULL
        else:
            options['input'] = stdin if isinstance(stdin, bytes) else stdin.encode('utf-8')
        completed = subprocess.run([str(arg) for arg in args], **options, **popen_extras())
        return Result(completed.returncode, completed.stdout, completed.stderr)

    def launcher(self, *args, stdin=None, cwd=None, env=None):
        return self.run_command([BASH, SYLGEN, *args], stdin=stdin,
                                cwd=cwd or self.data, env=env)

    def script(self, name, *args, stdin=None, env=None):
        """Run ``python -m scripts.<name>`` from the project root."""
        env = env or self.env(PYTHONUTF8='1', PYTHONIOENCODING='utf-8')
        return self.run_command([sys.executable, '-m', f'scripts.{name}', *args],
                                stdin=stdin, cwd=PROJECT_ROOT, env=env)

    # -- assertions -------------------------------------------------------

    def assertNoTemporaryFilesLeft(self):
        leftovers = sorted(path.name for path in self.tmp.iterdir())
        self.assertEqual(leftovers, [], 'temporary files were left behind')

    def assertExit(self, result, status=0):
        self.assertEqual(result.returncode, status, result.describe())

    def assertFailure(self, result, message, status=1):
        self.assertExit(result, status)
        self.assertIn(message, result.err, result.describe())
        self.assertNotIn(RULE, result.out, 'a partial report was printed')

    def assertComposition(self, output, sequence, *, rna=False):
        """Check every number of an analysis report against ``sequence``."""
        bases = RNA_BASES if rna else DNA_BASES
        ambiguity_names = dict(AMBIGUITY_NAMES, V='Not U') if rna else AMBIGUITY_NAMES
        length = len(sequence)
        counts = {base: sequence.count(base) for base in bases}
        known = sum(counts.values())
        ambiguous = length - known
        pair = 'AU' if rna else 'AT'

        self.assertEqual(reported_length(output), length)
        self.assertRegex(output, rf'(?m)^Length: [\d,]+ {"base" if length == 1 else "bases"}$')

        if ambiguous:
            match = re.search(r'^Known bases: ([\d,]+) (bases?) \((\d+\.\d\d)%\)$', output, re.M)
            self.assertIsNotNone(match, output)
            self.assertEqual(int(match.group(1).replace(',', '')), known)
            self.assertEqual(match.group(2), 'base' if known == 1 else 'bases')
            self.assertAlmostEqual(float(match.group(3)), known / length * 100, delta=0.006)
            match = re.search(r'^Ambiguous bases: ([\d,]+) (bases?) \((\d+\.\d\d)%\)$', output, re.M)
            self.assertIsNotNone(match, output)
            self.assertEqual(int(match.group(1).replace(',', '')), ambiguous)
            self.assertEqual(match.group(2), 'base' if ambiguous == 1 else 'bases')
            self.assertAlmostEqual(float(match.group(3)), ambiguous / length * 100, delta=0.006)
        else:
            self.assertNotIn('Known bases:', output)
            self.assertNotIn('Ambiguous bases:', output)

        for base in bases:
            count, percent = table_row(output, f'{BASE_NAMES[base]} ({base})')
            self.assertEqual(count, counts[base], base)
            self.assertAlmostEqual(percent, counts[base] / known * 100 if known else 0.0,
                                   delta=0.006, msg=base)

        if ambiguous:
            self.assertIn('AMBIGUOUS NUCLEOTIDE COMPOSITION', output)
        else:
            self.assertNotIn('AMBIGUOUS NUCLEOTIDE COMPOSITION', output)
        for code, name in ambiguity_names.items():
            label = f'{name} ({code})'
            count = sequence.count(code)
            if count:
                reported, percent = table_row(output, label)
                self.assertEqual(reported, count, label)
                self.assertAlmostEqual(percent, count / length * 100, delta=0.006, msg=label)
            else:
                self.assertNotRegex(output, rf'(?m)^{re.escape(label)}', label)

        # S (G or C) and W (A or T/U) count towards GC and AT respectively.
        weak, strong=sequence.count('W'), sequence.count('S')
        denominator = known + weak + strong
        at = (counts[bases[0]] + counts[bases[1]] + weak) / denominator * 100 if known else 0.0
        gc = (counts['G'] + counts['C'] + strong) / denominator * 100 if known else 0.0
        self.assertAlmostEqual(percentage(output, f'{pair} content'), at, delta=0.006)
        self.assertAlmostEqual(percentage(output, 'GC content'), gc, delta=0.006)

    def assertReverseComplement(self, output, sequence, *, rna=False):
        self.assertLinesEqual(reverse_complement_lines(output),
                              wrap(reverse_complement(sequence, rna)))

    def assertLinesEqual(self, actual, expected):
        """Like assertEqual for two lists of lines, but fails fast on big inputs.

        ``assertEqual`` builds a full diff, which takes minutes when two lists of
        thousands of long lines differ. This reports only the first difference.
        """
        if actual == expected:
            return
        for index, (got, want) in enumerate(zip(actual, expected)):
            if got != want:
                self.fail(f'line {index + 1} differs:\n  got:      {got[:100]!r}\n'
                          f'  expected: {want[:100]!r}\n'
                          f'({len(actual)} lines produced, {len(expected)} expected)')
        self.fail(f'{len(actual)} lines produced, {len(expected)} expected; '
                  'the common lines are identical')
