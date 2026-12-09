
<picture>
  <source media="(prefers-color-scheme: light)" srcset="assets/sylgen_elongated_light.svg">
  <source media="(prefers-color-scheme: dark)" srcset="assets/sylgen_elongated_dark.svg">
  <img alt="SylGen — Plant Sequence Analysis" src="assets/sylgen_elongated_dark.svg">
</picture>
<br><br>

<p align="left">
  <picture>
    <source media="(prefers-color-scheme: light)" srcset="assets/light_python_banner.svg">
    <source media="(prefers-color-scheme: dark)" srcset="assets/dark_python_banner.svg">
    <img alt="Python badge" src="assets/dark_python_banner.svg" height="65" style="margin-right: 12px;">
  </picture>
  &nbsp;&nbsp;
  <picture>
    <source media="(prefers-color-scheme: light)" srcset="assets/light_bash_banner.svg">
    <source media="(prefers-color-scheme: dark)" srcset="assets/dark_bash_banner.svg">
    <img alt="Bash badge" src="assets/dark_bash_banner.svg" height="65">
  </picture>
</p>

# Sylvagenesis (SylGen)

Sylvagenesis is a set of command-line bioinformatics tools developed for the validation, processing and analysis of DNA and RNA nucleotide sequences. Its biological scope is focused on the study of plant nuclear genes, with an emphasis on the analysis of individual sequences.

The project implements nucleotide composition analysis, calculation of base frequencies and percentages, determination of AT/GC or AU/GC content, generation of complementary strands and DNA-to-RNA transcription.

For data processing, it uses a chunk-based methodology, allowing it to handle FASTA, TXT and plain-text input without loading the entire contents into memory. It supports the IUPAC nucleotide ambiguity codes and displays results as plain-text statistics directly in the terminal.

Sylvagenesis is developed using Python and Bash, without external Python dependencies.

## Requirements

- Python 3.10 or later
- Bash 4.4 or later
- Git for cloning the repository

The project documentation confirms that no external Python dependencies are required.

## Installation

```sh
git clone https://github.com/BrayanHernandez012/sylgen.git
cd sylgen
chmod +x sylgen
```

## Usage

Run the commands from the repository directory. Each operation accepts a FASTA file and can also read FASTA data from standard input.

```sh
./sylgen --help

./sylgen --dna-analysis examples/DNA_AT1G65900.fasta

./sylgen --rna-analysis examples/mRNA_AY087000.fasta

./sylgen --transcription examples/DNA_AT5G10140.fasta

./sylgen examples/mRNA_SEC1A.fasta

cat examples/DNA_AT1G65900.fasta | ./sylgen --dna-analysis
```

Running `./sylgen` without arguments starts an interactive session. Supported input formats and nucleotide codes are described in [`docs/usage.md`](docs/usage.md); installation details are available in [`docs/installation.md`](docs/installation.md).

## Processing Methodology

Sylvagenesis uses a launcher to manage the execution of its Python scripts. The processing workflow depends on the input method and the operation selected by the user.

### Launcher and Script Execution

When the user selects an operation, the launcher activates the corresponding Python script:

- **DNA Analysis:** activates the DNA analysis script.
- **RNA Analysis:** activates the RNA analysis script.
- **Transcription:** activates the transcription script.

The launcher passes the input file path to the selected script, which is then responsible for loading and processing the file.

### File Input and Piped Input

Sylvagenesis supports two input methods:

- **File input:** the launcher passes the file path to the selected Python script. The script loads the file for processing.
- **Piped input:** the launcher forwards the sequence through standard input (stdin). The selected script copies the received data into a temporary FASTA file, created in the operating system's default temporary directory. This file is used for subsequent processing and is removed after use.

### Chunk-Based Processing

File processing is performed in chunks of **4,095 characters** rather than loading the entire input into memory at once. This approach is used when handling FASTA, TXT and plain-text input files.


## Repository structure

```text
sylgen/
├── .github/
│   └── workflows/
│       ├── tests.yaml
│       └── update_release_branch.yaml
├── assets/
│   ├── dark_bash_banner.svg
│   ├── dark_python_banner.svg
│   ├── light_bash_banner.svg
│   ├── light_python_banner.svg
│   ├── sylgen_compact_dark.svg
│   ├── sylgen_compact_light.svg
│   ├── sylgen_elongated_dark.svg
│   ├── sylgen_elongated_light.svg
│   ├── sylgen_extended_dark.svg
│   ├── sylgen_extended_light.svg
│   ├── sylgen_minimum_dark.svg
│   ├── sylgen_minimum_light.svg
│   ├── sylgen_standard_dark.svg
│   └── sylgen_standard_light.svg
├── core/
│   ├── __init__.py
│   ├── dna.py
│   ├── fasta.py
│   ├── rna.py
│   └── transcribe.py
├── docs/
│   ├── biology.md
│   ├── installation.md
│   ├── math.md
│   └── usage.md
├── examples/
│   ├── DNA_AC007323.fasta
│   ├── DNA_AT1G65900.fasta
│   ├── DNA_AT5G10140.fasta
│   ├── mRNA_AT1G76400.fasta
│   ├── mRNA_AY087000.fasta
│   └── mRNA_SEC1A.fasta
├── scripts/
│   ├── dna_analysis.py
│   ├── rna_analysis.py
│   └── transcription.py
├── tests/
│   ├── integration/
│   │   ├── __init__.py
│   │   ├── helpers.py
│   │   ├── test_analysis_scripts.py
│   │   └── test_launcher.py
│   └── unit/
│       ├── data/
│       │   ├── sequence.fasta
│       │   └── short_sequence.fasta
│       ├── __init__.py
│       ├── test_dna.py
│       ├── test_fasta.py
│       ├── test_rna.py
│       └── test_transcribe.py
├── .gitattributes
├── .gitignore
├── CODE_OF_CONDUCT.md
├── CONTRIBUTING.md
├── LICENSE
├── README.md
├── STYLE_GUIDE.md
└── sylgen
```

## Documentation

Explore the project documentation:

| Document | Description |
|:---|:---|
| [Installation Guide](docs/installation.md) | Installation requirements and setup instructions. |
| [Usage Guide](docs/usage.md) | Commands, input methods and examples of use. |
| [Biological Context](docs/biology.md) | Biological scope, terminology and limitations of the project. |
| [Mathematical Documentation](docs/math.md) | Mathematical definitions, formulas and calculation methods. |

## Run tests

```sh
python3 -m unittest discover -s tests -v
```

## Contributing

Contributing
Contributions are welcome! Whether you want to report a bug, suggest an improvement, correct documentation or contribute code, your input can help improve Sylvagenesis.
Before participating, please take a moment to read the following documents:
- [Contributing Guidelines](CONTRIBUTING.md) — explains the contribution process and development conventions.
- [Code of Conduct](CODE_OF_CONDUCT.md) — outlines the standards of behaviour expected within the project community.

Thank you for taking the time to contribute to Sylvagenesis!

## Licence

This project is distributed under the Mozilla Public License 2.0. Consult the [Licence](LICENSE).

## Author

Brayan Hernández San Juan
