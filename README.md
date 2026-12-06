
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

```mermaid
flowchart LR
    ROOT["📁 sylgen/"]

    ROOT --- GH["📁 .github/"]
    ROOT --- AS["📁 assets/"]
    ROOT --- CO["📁 core/"]
    ROOT --- DO["📁 docs/"]
    ROOT --- EX["📁 examples/"]
    ROOT --- SC["📁 scripts/"]
    ROOT --- TE["📁 tests/"]

    ROOT --- GI["🔀 .gitignore"]
    ROOT --- CC["🛡️ CODE_OF_CONDUCT.md"]
    ROOT --- CT["🤝 CONTRIBUTING.md"]
    ROOT --- LI["⚖️ LICENSE"]
    ROOT --- RE["📖 README.md"]
    ROOT --- SH["🚀 sylgen"]
    ROOT --- ST["📏 STYLE_GUIDE.md"]

    GH --- WF["📁 workflows/"]
    WF --- W1["⚙️ tests.yaml"]

    AS --- A1["🖼️ dark_bash_banner.svg"]
    AS --- A2["🖼️ dark_python_banner.svg"]
    AS --- A3["🖼️ light_bash_banner.svg"]
    AS --- A4["🖼️ light_python_banner.svg"]
    AS --- A5["🖼️ sylgen_compact_dark.svg"]
    AS --- A6["🖼️ sylgen_compact_light.svg"]
    AS --- A7["🖼️ sylgen_elongated_dark.svg"]
    AS --- A8["🖼️ sylgen_elongated_light.svg"]
    AS --- A9["🖼️ sylgen_extended_dark.svg"]
    AS --- A10["🖼️ sylgen_extended_light.svg"]
    AS --- A11["🖼️ sylgen_minimum_dark.svg"]
    AS --- A12["🖼️ sylgen_minimum_light.svg"]
    AS --- A13["🖼️ sylgen_standard_dark.svg"]
    AS --- A14["🖼️ sylgen_standard_light.svg"]

    CO --- C1["🐍 __init__.py"]
    CO --- C2["🐍 dna.py"]
    CO --- C3["🐍 fasta.py"]
    CO --- C4["🐍 rna.py"]
    CO --- C5["🐍 transcribe.py"]

    DO --- D1["M ⬇️ biology.md"]
    DO --- D2["M ⬇️ installation.md"]
    DO --- D3["M ⬇️ math.md"]
    DO --- D4["M ⬇️ usage.md"]

    EX --- E1["🧬 DNA_AC007323.fasta"]
    EX --- E2["🧬 DNA_AT1G65900.fasta"]
    EX --- E3["🧬 DNA_AT5G10140.fasta"]
    EX --- E4["🧬 mRNA_AT1G76400.fasta"]
    EX --- E5["🧬 mRNA_AY087000.fasta"]
    EX --- E6["🧬 mRNA_SEC1A.fasta"]

    SC --- S1["🐍 dna_analysis.py"]
    SC --- S2["🐍 rna_analysis.py"]
    SC --- S3["🐍 transcription.py"]

    TE --- TI["📁 integration"]
    TE --- TU["📁 unit"]

    TI --- I1["🐍 __init__.py"]
    TI --- I2["🐍 helpers.py"]
    TI --- I3["🐍 test_analysis_scripts.py"]
    TI --- I4["🐍 test_launcher.py"]

    TU --- TD["📁 data"]
    TU --- U1["🐍 __init__.py"]
    TU --- U2["🐍 test_dna.py"]
    TU --- U3["🐍 test_fasta.py"]
    TU --- U4["🐍 test_rna.py"]
    TU --- U5["🐍 test_transcribe.py"]

    TD --- T1["🧬 sequence.fasta"]
    TD --- T2["🧬 short_sequence.fasta"]

    classDef root fill:#17190F,color:#DDD8D1,stroke:#17190F,stroke-width:3px
    classDef folder fill:#303222,color:#DDD8D1,stroke:#4C4C37,stroke-width:2px
    classDef subfolder fill:#4C4C37,color:#DDD8D1,stroke:#6A6751,stroke-width:2px
    classDef svg fill:#6A6751,color:#DDD8D1,stroke:#8C856E
    classDef python fill:#8C856E,color:#17190F,stroke:#6A6751
    classDef fasta fill:#B1A790,color:#17190F,stroke:#8C856E
    classDef document fill:#DDD8D1,color:#17190F,stroke:#B1A790
    classDef other fill:#6A6751,color:#DDD8D1,stroke:#8C856E

    class ROOT root
    class GH,AS,CO,DO,EX,SC,TE folder
    class WF,TI,TU,TD subfolder

    class A1,A2,A3,A4,A5,A6,A7,A8,A9,A10,A11,A12,A13,A14 svg

    class C1,C2,C3,C4,C5,S1,S2,S3,I1,I2,I3,I4,U1,U2,U3,U4,U5 python

    class E1,E2,E3,E4,E5,E6,T1,T2 fasta

    class D1,D2,D3,D4,RE,CC,CT,ST document
    class GI,LI,SH,W1 other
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
