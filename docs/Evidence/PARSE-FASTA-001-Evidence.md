# Evidence: PARSE-FASTA-001 - FASTA Parsing

## Test Unit
- **ID:** PARSE-FASTA-001
- **Area:** FileIO
- **Methods:** Parse, ParseFile, ParseFileAsync, ToFasta, WriteFile

## Authoritative Sources

### Primary Sources

1. **Wikipedia - FASTA Format**
   - URL: https://en.wikipedia.org/wiki/FASTA_format
   - Accessed: 2026-02-05 · re-fetched 2026-10-14 (SRC citation audit: supports the claims above)
   
2. **NCBI BLAST Help - Query Input**
   - URL: https://blast.ncbi.nlm.nih.gov/doc/blast-topics/
   - Accessed: 2026-02-05

3. **NCBI FASTA Specification**
   - URL: https://www.ncbi.nlm.nih.gov/blast/fasta.shtml
   - Referenced by Wikipedia

### Original Papers
- Lipman DJ, Pearson WR (1985). "Rapid and sensitive protein similarity searches". Science. 227(4693):1435–41
- Pearson WR, Lipman DJ (1988). "Improved tools for biological sequence comparison". PNAS. 85(8):2444–8

## Format Specification (from Sources)

### Structure
1. **Description Line (defline/header)**
   - Begins with `>` (greater-than symbol)
   - First word is the sequence identifier
   - Rest (after space/tab) is optional description
   - All in a single line

2. **Sequence Lines**
   - Follow immediately after header
   - Recommended: ≤80 characters per line (Wikipedia: "typically no more than 80 characters")
   - Original format: no longer than 120 characters, usually ≤80
   - Can be multi-line (interleaved) or single-line (sequential)
   - Whitespace is ignored within sequence

### Character Sets

#### Opt-in alphabet code sets (retrieved 2026-06-24)

The default parser is strict DNA-only (A/C/G/T). Opt-in `SequenceAlphabet` modes accept the
following code sets, captured verbatim from the sources below:

**IUPAC nucleotide** — A C G T U R Y S W K M B D H V N + gap `-`.
- Source: NC-IUB (1985), "Nomenclature for Incompletely Specified Bases in Nucleic Acid Sequences",
  *Nucleic Acids Research* 13(9):3021–3030. Retrieved via Wikipedia "Nucleic acid notation"
  (https://en.wikipedia.org/wiki/Nucleic_acid_notation, fetched 2026-06-24), which reproduces the
  NC-IUB table: W=A,T; S=C,G; M=A,C; K=G,T; R=A,G; Y=C,T; B=C,G,T; D=A,G,T; H=A,C,T; V=A,C,G;
  N=A,C,G,T; `-`=gap.
- Cross-confirmed: bioinformatics.org IUPAC table (https://www.bioinformatics.org/sms/iupac.html,
  fetched 2026-06-24) — same code set plus `.`/`-` gap.

**RNA** — A C G U.
- Source: bioinformatics.org IUPAC nucleotide table (above) lists U=Uracil (RNA); RNA mode accepts
  the four RNA bases A C G U.

**Protein (IUPAC amino-acid one-letter codes)** — 20 standard A R N D C Q E G H I L K M F P S T W Y V
plus ambiguity B (Asx), Z (Glx), J (Xle), X (Xaa), rare U (Sec), O (Pyl), and stop `*`.
- Source: bioinformatics.org IUPAC amino-acid table
  (https://www.bioinformatics.org/sms2/iupac.html, fetched 2026-06-24): A=Ala, B=Asx, C=Cys, D=Asp,
  E=Glu, F=Phe, G=Gly, H=His, I=Ile, J=Xle, K=Lys, L=Leu, M=Met, N=Asn, O=Pyl, P=Pro, Q=Gln, R=Arg,
  S=Ser, T=Thr, U=Sec, V=Val, W=Trp, X=Xaa, Y=Tyr, Z=Glx, `*`=Ter.
- Cross-confirmed: NCBI BLAST topics (https://blast.ncbi.nlm.nih.gov/doc/blast-topics/, fetched
  2026-06-24) — amino-acid codes for BLASTP/TBLASTN include U (selenocysteine), X (any), `*` (stop);
  and FASTA accepts the IUPAC degenerate nucleotide codes (K S Y M W R B D H V).

#### Nucleic Acid Codes (from NCBI/Wikipedia)
| Code | Meaning |
|------|---------|
| A | Adenine |
| C | Cytosine |
| G | Guanine |
| T | Thymine |
| U | Uracil (RNA) |
| N | Any (A/C/G/T/U) |
| R | Purine (A/G) |
| Y | Pyrimidine (C/T/U) |
| K | Keto (G/T/U) |
| M | Amino (A/C) |
| S | Strong (G/C) |
| W | Weak (A/T/U) |
| B | Not A (C/G/T/U) |
| D | Not C (A/G/T/U) |
| H | Not G (A/C/T/U) |
| V | Not T/U (A/C/G) |
| - | Gap |

### Multi-FASTA Format
- Multiple sequences in one file
- Each sequence starts with `>`
- Concatenation of single-FASTA entries

### Edge Cases (Documented)

1. **Empty Content**
   - Should return empty/no sequences

2. **Blank Lines**
   - "Blank lines are not allowed in the middle of FASTA input" (NCBI)
   - Common practice: skip blank lines in parsers

3. **Whitespace in Sequence**
   - "Anything other than a valid character would be ignored (including spaces, tabulators)" (Wikipedia)

4. **Case Sensitivity**
   - "lower-case letters are accepted and are mapped into upper-case" (NCBI/Wikipedia)

5. **Header without Sequence**
   - Not explicitly defined; implementation-specific

6. **Special Characters in Headers**
   - NCBI defines specific identifier formats (gi|, gb|, etc.)
   - Pipes (`|`) are part of NCBI identifier format

7. **Line Width for Output**
   - Historical: 80 characters (terminal width)
   - Modern: configurable, typically 60-80

## Test Categories from Evidence

### Must Test (Format Specification)
1. Single sequence parsing
2. Multi-sequence parsing  
3. Multi-line sequence concatenation
4. Header ID/description parsing
5. Empty input handling
6. ToFasta output formatting
7. Line width wrapping on output
8. Round-trip integrity

### Should Test (Documented Behavior)
1. Header without description
2. Whitespace/blank line handling in sequence
3. Special characters in headers (pipes, colons)
4. Very long sequences
5. File I/O operations

### Could Test (Edge Cases)
1. Unicode in descriptions
2. NCBI-format identifiers
3. Performance with large files
4. Async file reading

## Implementation Notes

Current implementation (`FastaParser.cs`):
- Uses `>` as header marker
- Splits header on space/tab to extract ID and description (per Wikipedia/NCBI)
- Strips all whitespace from sequence lines (per Wikipedia: "spaces, tabulators... would be ignored")
- Blank lines are skipped (defensive handling per NCBI: "Blank lines are not allowed")
- Case mapping to uppercase handled by DnaSequence (per Wikipedia/NCBI: "lower-case letters are accepted and are mapped into upper-case")
- Line width configurable (default 80, per Wikipedia/NCBI/LOC convention)
- Returns `FastaEntry` with Id, Description, and DnaSequence
- Header without sequence is not yielded (per NCBI: "The line after the FASTA definition line begins the nucleotide sequence")

## Review 2026-09 (campaign B20) — reference cross-checks

Sources opened: Biopython 1.88 `Bio.SeqIO.FastaIO` source (`SimpleFastaParser`, `FastaIterator`,
`FastaPearsonIterator`, `FastaWriter.write_record`); William Pearson's fasta36
`src/nmgetlib.c` (https://raw.githubusercontent.com/wrpearson/fasta36/master/src/nmgetlib.c —
`agetlib`: `if (*seqb==';') { ... continue; }`, i.e. `;` lines inside a record are comments).

| Case | Reference output (Biopython 1.88) | Seqeron |
|------|-----------------------------------|---------|
| `FastaWriter(wrap=0)` on `s1 demo` / `ACGTACGTAC` | `>s1 demo\nACGTACGTAC\n` | `ToFasta(lineWidth: 0)` identical (was an infinite loop) |
| `FastaWriter(wrap=-1)` | `ValueError` | `ArgumentOutOfRangeException` |
| "fasta-pearson" `>s1 desc\n;comment line\nACGT\n;another\nGGCC\n>s2\n;c\nTTAA\n` | `[("s1","ACGTGGCC"),("s2","TTAA")]` | identical (was `ArgumentException` on `;`) |
| "fasta-pearson" `;leading comment\n;more\n>s1 d\nAC\n` | `[("s1","s1 d","AC")]` | identical |
| id of `>s1\x0bdesc` / `>s1\xa0desc x` | `s1` / `s1` | `s1` / `s1` (was only space/tab split) |
| `FastaWriter(wrap=4)` on `>p1 prot\nmwyx\nBZJUO*` | `>p1 prot\nmwyx\nBZJU\nO*\n` | `ToFasta(FastaRecord, 4)` → same layout, uppercased (NCBI rule) |

Documented divergences kept: header-only records are not yielded (Biopython yields empty
records); lowercase is uppercased (Biopython preserves case); the default path is strict DNA.


## B20 audit R1-WP3 (2026-12-23)

- Biopython 1.89 `Bio/SeqIO/FastaIO.py` (`FastaIterator`, `FastaPearsonIterator`): a title line without sequence lines yields a record with an empty `Seq`; residues are not validated or re-cased. `FastaWriter` writes `>a\n` (wrapped) / `>a\n\n` (wrap=0) for an empty sequence.
- fasta36 `src/nmgetlib.c` `agetlib`: the record search stops at the first line beginning `>` **or** `;` (that line is the title); inside a record `;` lines are skipped. Implemented as `FastaReadOptions.LegacySemicolonTitle`.
- This supersedes the earlier "Header without sequence is not yielded" statement above.

## Compressed input (B20 R3-WP5, F131, F133)

A gzip FASTA gave no records. pysam 0.24.1 `FastxFile` (kseq over htslib) reads gzip and BGZF input and raises on a
truncated one.
