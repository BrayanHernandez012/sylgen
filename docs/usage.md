# Usage

SylGen provides three command-line tools for working with plant nuclear DNA and RNA sequences. All operations are accessed through the `sylgen` launcher.

## Table of contents

- [Getting started](#getting-started)
- [Command syntax](#command-syntax)
- [DNA sequence analysis](#dna-sequence-analysis)
- [RNA sequence analysis](#rna-sequence-analysis)
- [DNA transcription](#dna-transcription)
- [Reading from standard input](#reading-from-standard-input)
- [Input requirements](#input-requirements)
- [Output and error handling](#output-and-error-handling)

## Getting started

Run the launcher from the root directory of the repository:

```bash
./sylgen --help
```

This displays the available commands and their basic syntax.

If the launcher does not have execution permission, run:

```bash
bash sylgen --help
```

## Command syntax

SylGen accepts the following command structures:

```bash
./sylgen [FILE]
./sylgen MODE [FILE]
./sylgen --help
```

Where:

- `MODE` specifies the operation to perform.
- `FILE` is the path to a FASTA file.

The available modes are:

| Mode | Description |
|---|---|
| `--dna-analysis` | Analyse a DNA sequence. |
| `--rna-analysis` | Analyse an RNA sequence. |
| `--transcription` | Transcribe a DNA sequence into RNA. |

### Interactive mode

Running SylGen without arguments starts an interactive session:

```bash
./sylgen
```

The launcher asks which operation to perform:

```text
Tools for plant nuclear sequences
What would you like to do?
1) Analyse a DNA sequence
2) Analyse an RNA sequence
3) Transcribe DNA to RNA
```

After selecting an operation, enter the path to the FASTA file when prompted.

You can also provide the file path first:

```bash
./sylgen examples/DNA_AT1G65900.fasta
```

The launcher will ask which operation to perform.

## DNA sequence analysis

Use `--dna-analysis` to validate and analyse a DNA sequence.

```bash
./sylgen --dna-analysis examples/DNA_AT1G65900.fasta
```

The analysis report includes:

1. FASTA header.
2. Sequence length.
3. Number and percentage of known and ambiguous bases, when ambiguity is present.
4. Nucleotide composition (A, T, G and C).
5. Ambiguous nucleotide composition, when applicable.
6. AT and GC content.
7. Reverse complement.

### Example

```text
================================================================================
                             DNA SEQUENCE ANALYSIS
================================================================================
NC_003070.9:c24518601-24515758 Arabidopsis thaliana chromosome 1 sequence
Length: 2,844 bases

NUCLEOTIDE COMPOSITION
----------------------------------------
 Base           Count     % of known
----------------------------------------
Adenine (A)       872      30.66%
Thymine (T)       967      34.00%
Guanine (G)       488      17.16%
Cytosine (C)      517      18.18%

BASE-PAIR CONTENT
AT content: 64.66%
GC content: 35.34%

REVERSE COMPLEMENT
...
================================================================================
```

The reverse complement is printed in lines of up to 80 characters.

## RNA sequence analysis

Use `--rna-analysis` to validate and analyse an RNA sequence.

```bash
./sylgen --rna-analysis examples/mRNA_AY087000.fasta
```

The analysis report includes:

1. FASTA header.
2. Sequence length.
3. Number and percentage of known and ambiguous bases, when ambiguity is present.
4. Nucleotide composition (A, U, G and C).
5. Ambiguous nucleotide composition, when applicable.
6. AU and GC content.
7. Reverse complement.

RNA analysis follows the same general structure as DNA analysis, with uracil (U) replacing thymine (T).

### Example

```text
================================================================================
                             RNA SEQUENCE ANALYSIS
================================================================================
AY087000.1 Arabidopsis thaliana clone 3033 mRNA, complete sequence
Length: 1,268 bases
Known bases: 1,267 bases (99.92%)
Ambiguous bases: 1 base (0.08%)

NUCLEOTIDE COMPOSITION
----------------------------------------
 Base           Count     % of known
----------------------------------------
Adenine (A)       344      27.15%
Uracil (U)        387      30.54%
Guanine (G)       289      22.81%
Cytosine (C)      247      19.49%

AMBIGUOUS NUCLEOTIDE COMPOSITION
----------------------------------------
 Base            Count     % of total
----------------------------------------
Amino (M)            1       0.08%

BASE-PAIR CONTENT
AU content: 57.70%
GC content: 42.30%

REVERSE COMPLEMENT
...
================================================================================
```

The reverse complement is printed in lines of up to 80 characters.

## DNA transcription

Use `--transcription` to transcribe a DNA sequence into RNA.

```bash
./sylgen --transcription examples/DNA_AT5G10140.fasta
```

The input sequence is interpreted as the noncoding (template) DNA strand.

The operation:

1. Validates the DNA sequence.
2. Determines its length.
3. Complements the DNA bases with their corresponding RNA bases.
4. Reverses the resulting sequence to produce the transcript in the 5' to 3' direction.

The resulting RNA sequence is printed in lines of up to 80 characters.

### Example

For an input sequence:

```text
ATGC
```

The transcription process produces:

```text
GCAU
```

The input is treated as the noncoding strand, so transcription involves complementary base pairing and reversal of the resulting sequence.

## Reading from standard input

SylGen supports reading FASTA data from standard input (`stdin`).

This allows sequences to be passed directly from other programs without saving them manually to a file.

To use this feature, provide the operation but omit the file path.

### Examples

DNA analysis:

```bash
cat examples/DNA_AT1G65900.fasta | ./sylgen --dna-analysis
```

RNA analysis:

```bash
cat examples/mRNA_AY087000.fasta | ./sylgen --rna-analysis
```

DNA transcription:

```bash
cat examples/DNA_AT5G10140.fasta | ./sylgen --transcription
```

SylGen stores the incoming data in a temporary file because its operations require multiple passes over the sequence. Temporary files are removed after execution.

## Input requirements

SylGen is designed to process individual plant nuclear DNA and RNA sequences.

### FASTA format

The input should contain one sequence in FASTA format:

```text
>Sequence identifier
ATGCGATCGATCGATCG
```

The FASTA header is optional. If no header is detected, the report displays:

```text
Header not found
```

### Supported nucleotide characters

SylGen supports the four standard nucleotide bases and the IUPAC ambiguity codes.

| Code | DNA | RNA | Meaning |
|---|---|---|---|
| A | A | A | Adenine |
| T / U | T | U | Thymine / Uracil |
| G | G | G | Guanine |
| C | C | C | Cytosine |
| R | R | R | A or G |
| Y | Y | Y | C or T / U |
| S | S | S | G or C |
| W | W | W | A or T / U |
| K | K | K | G or T / U |
| M | M | M | A or C |
| B | B | B | C, G or T / U |
| D | D | D | A, G or T / U |
| H | H | H | A, C or T / U |
| V | V | V | A, C or G |
| N | N | N | Any nucleotide |

DNA sequences must use `T`, while RNA sequences must use `U`.

Lowercase nucleotide characters and unsupported symbols are rejected.

### Additional restrictions

- Only one FASTA record is supported per input file.
- Multiple FASTA records are rejected.
- Input files must use UTF-8 encoding.
- Sequence gaps represented by hyphens (`-`) are removed during sequence reading.
- Empty sequences are not accepted.

## Output and error handling

All reports are written to standard output (`stdout`).

Errors are reported to standard error (`stderr`) and terminate execution with a non-zero exit status.

Common errors include:

- Input file not found.
- Input path points to a directory.
- Insufficient file permissions.
- Invalid nucleotide characters.
- Multiple FASTA records.
- Empty sequence.
- Invalid UTF-8 encoding.
- Missing input when neither a file nor piped data is provided.

For additional information about installation and system requirements, see [Installation](instalation.md).
