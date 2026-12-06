# Biological context

## 1. Biological scope and domain
* **Unit of analysis:** The tool works at the level of individual genes, not whole genomes or chromosomes. It analyses one sequence at a time, in isolation, without multigene comparison or joint analysis of alleles or polymorphisms.
* **Lineage and compartment:** The focus is on nuclear genes in plants, within the scope of plant eukaryotic nuclear genetics. Organelle genomes (chloroplast and mitochondrial) and bacterial or other prokaryotic genetics are outside the scope.
* **Differences from organelles and bacteria:** Plant organelles have their own processes, such as RNA editing, and alternative start codons such as `GTG` are common in bacteria. This model assumes a plant nuclear context.
* **Current version:** Nucleotide sequence composition analysis, generation of a complementary sequence and a reverse complement, and transcription of DNA into RNA from the template or non-coding strand.

## 2. Polarity, strands and transcription
* **Reading orientation:** Input sequences are interpreted in the conventional 5' to 3' direction, from left to right.
* **Input strand and transcription:** In the current version, the DNA sequence supplied for transcription is the template or non-coding strand, written in the 5' to 3' direction. DNA strands are antiparallel, and RNA polymerase synthesises RNA in the 5' to 3' direction while reading the template strand in the 3' to 5' direction. The transcript is therefore obtained by complementary pairing, using uracil in the RNA, and reversing the order. The resulting RNA sequence is in the 5' to 3' direction.
* **Biological identity of the output RNA:** The output represents a direct conversion to an RNA sequence in the 5' to 3' direction. It does not model intron *splicing*, *capping*, polyadenylation or other post-transcriptional processing involved in producing a mature nuclear mRNA.
* **Reverse complement in DNA:** The reverse complement represents the antiparallel complementary strand in the 5' to 3' orientation.

## 3. Alphabet, IUPAC ambiguities and gaps
* **Accepted alphabets and IUPAC ambiguities:** The scripts accept canonical bases and IUPAC ambiguity codes. In DNA, thymine is represented by `T`; in RNA, it is represented by `U`. A character outside the appropriate alphabet causes an error, except for hyphens, which are ignored.
* **Separation between DNA and RNA:** DNA and RNA are treated as separate alphabet domains. Thymine (`T`) belongs to DNA and uracil (`U`) to RNA; the RNA analysis does not accept `T`, and the DNA analysis does not accept `U`.
* **Gaps (`-`):** Hyphens are ignored by the scripts and contribute no information to their results. They are therefore excluded from counts and from the effective length used to describe composition.
* **Lower-case letters and *soft-masking*:** Input is converted to upper case. Lower-case letters are not interpreted as *soft-masking* annotations (for example, masked repetitive or low-complexity regions), and that distinction is not preserved.

## 4. Nucleotide composition and biological limitations
* **Canonical versus ambiguous bases:** Separating canonical bases from ambiguous ones avoids treating uncertain or degenerate positions as though they had a single known identity.
* **AT/GC content and the `W`/`S` codes:** In compositional classification, `W` belongs to the AT group because it represents `A` or `T` in DNA, and `A` or `U` in RNA; `S` belongs to the GC group because it represents `G` or `C`. The analysis produces two counts: weak positions, corresponding to the AT group, and strong positions, corresponding to the GC group. The percentages are calculated over canonical positions together with `W` and `S` positions. The other IUPAC ambiguity codes are accepted as input but are not counted in these percentages.
* **Interpretation limits:** Global metrics lose resolution or biological meaning for very short or fragmented sequences, or when functional identity or coding potential is inferred from sequence alone, without annotation context.
