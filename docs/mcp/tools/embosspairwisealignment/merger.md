# merger

EMBOSS merger: merge two overlapping nucleotide sequences.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossPairwiseAlignment |
| **Tool Name** | `merger` |
| **Method ID** | `SequenceAligner.Merger` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 merger: merges two overlapping nucleotide sequences into one. A global alignment with free end gaps (the program's embAlignPathCalc / embAlignWalkNWMatrix: single-precision path matrices, a gap of length k costs gapOpen + (k - 1) * gapExtend, EDNAFULL scores or the named matrix) is walked column by column: identical bases are copied, an N takes the other sequence's base, and a mismatch or gap takes the base of the sequence with the better quality around the position (2 points per A/C/G/T/U, 1 per other IUPAC code, 0 per N and off the end, windows of 5, 10, 20 on both sides, equal = sequence A) and is listed in conflicts (positions 1-based, '.' = gap). The unaligned head / tail of the sequence that sticks out is appended; mergedSequence is lower case except the bases chosen at conflicts and next to an N (upper case), as the program writes it. Verified against merger 6.6.0 on 450 random overlapping read pairs (point errors, indels, N / IUPAC codes, lower case, six gap-penalty settings): merged sequence, conflict lines and score equal on all. The program's own quirks are reproduced: the tail lines it appends to the alignment output (the warnings about unaligned ends are appended to the last conflict line) and the tail that is written twice into the merged sequence when both sequences have unaligned residues at the end (alignFormat / alignQualifiers return the program's text, verified on 620 runs including -aformat debug). Input sequences are read as EMBOSS reads them (A4-3, one shared reader): only letters and '*' are kept; gap characters (- . ~ ?), '#', '+', '_', digits, blanks and every other character are dropped first, and positions, lengths and scores count the cleaned sequence (e.g. needle of AC-GTTAGC.TT* and ACGTTAGCTT: score 58, length 11, as the program).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Emboss.PairwiseAlignment/EmbossPairwisePrograms.Merger.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.PairwiseAlignment/EmbossPairwisePrograms.Merger.cs)
- Algorithm doc: [Semi_Global_Alignment.md](../../../algorithms/Alignment/Semi_Global_Alignment.md)
- Oracle: `scripts/alignment/generate_merger_oracle.py` -> `tests/Seqeron/Seqeron.Genomics.Emboss.PairwiseAlignment.Tests/TestData/Alignment/merger_oracle.tsv`

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequenceA` | string | Yes | First sequence (merger -asequence). |
| `sequenceB` | string | Yes | Second sequence (merger -bsequence). |
| `gapOpen` | number | No | Gap opening penalty (-gapopen, 0..100, default 50): a gap of length 1. (default: 50) |
| `gapExtend` | number | No | Gap extension penalty (-gapextend, 0..10, default 5). (default: 5) |
| `matrix` | string | No | Optional substitution matrix: any built-in matrix by EMBOSS, NCBI or Biopython name - BLOSUM62, PAM250, EBLOSUM30 ... EBLOSUM90, EPAM10 ... EPAM500, BLASTP (BLOSUM62 with the residues U = selenocysteine, O = pyrrolysine and J = leucine / isoleucine, as blastp scores them), GONNET1992, JONES, DAYHOFF, MDM78, BENNER6 / 22 / 74, JOHNSON, RISLER, GENETIC, FENG, LEVIN, MCLACHLAN, RAO, STR (protein; the fractional ones are scored exactly) or EDNAFULL, EDNAMAT, EDNASIMPLE, ENUC.4.4, BLASTN, MEGABLAST, HOXD70, TRANS (IUPAC DNA); or THE TEXT of a matrix instead of a name: several lines in the NCBI / EMBOSS / Biopython data-file format (a header line of symbols, then one row per symbol: the symbol and its scores; # lines are comments; scores may be decimals). When given, match/mismatch are ignored, residues are scored by the published table (any protein or IUPAC symbol of the matrix; case-insensitive) and gapOpen/gapExtend may be fractional (the EMBOSS needle/water models: gapOpen = -(G - E), gapExtend = -E for -gapopen G -gapextend E). The result then also carries the real-valued exactScore. |
| `sequenceQualifiers` | string | No | EMBOSS sequence-input qualifiers as on the command line with the input number: -sbegin1 3 -send1 -2 -sreverse1 -slower1 -supper1 -scircular1 -snucleotide1 -sprotein1 and the same with 2 for the second sequence. Measured on EMBOSS 6.6.0: merger does not trim its sequences - -sbegin / -send have no effect on it (the whole sequences are merged and the conflict positions count them); -sreverse reverse-complements a sequence, -snucleotide / -sprotein force the type (a protein pair is merged with BLOSUM62 unless a matrix is given). Omit to use the sequences as given. The text is resolved exactly as the EMBOSS program resolves it on its command line after the sequence arguments (ACD, 6.6.0): -sbegin1 3, -sbegin1=3, -nosreverse1, -sreverse1 N, any case, -/--/ prefix, and every UNIQUE abbreviation (-sbeg1, -sre2; uniqueness is decided among all qualifiers of the program, an ambiguous or unknown one is refused). The number is the sequence (1, and 2 for the second sequence of a two-sequence program; 1 for a program with one sequence). An unnumbered qualifier belongs to the LAST sequence given (-sbegin 3 is -sbegin2 3 in a two-sequence program) until a qualifier of another sequence ends that tie; after that it applies to all sequences. -sformat selects the file format of the text; -ufo -fformat -fopenfile name the feature file of a program that takes the features of its sequences (diffseq: the files are given by the tool); -sask -squick -sdbname -sid -iquery are accepted without effect (residue strings have no file); any other qualifier or a stray word is refused. |
| `alignFormat` | string | No | The alignment format of the program's output (-aformat: every format of EMBOSS, for example simple (the program's default), pair, markx0 .. markx10, sam, tcoffee, fasta, srspair, debug): with it (or with alignQualifiers) the tool runs the program itself and returns in 'alignment' the text the installed program writes to -outfile (the alignment of the overlap and the 'Conflicts' / 'WARNING' lines the program appends); the sequences are named a and b. |
| `alignQualifiers` | string | No | Alignment qualifiers as typed on the command line: -aaccshow -adesshow -ausashow -aglobal -awidth 60 -aname x ...; returns 'alignment' like alignFormat. With the program's own sequence qualifiers the inputs are those of sequenceQualifiers (-sbegin1 ..., -sbegin2 ...). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `mergedSequence` | string | The merged sequence (lower case, conflict bases upper case) |
| `score` | number | Alignment score (single precision) |
| `startA / startB` | integer | Residues of A / B before the aligned region (one of them is 0) |
| `alignedA / alignedB` | string | The aligned region with '.' for gaps |
| `conflicts` | array | `{ positionA, baseA, positionB, baseB, using }` (1-based) |
| `warnings` | array | Warning lines of the report (empty: unreachable with the program's walk) |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence is required (null) |
| 1001 | EMBOSS merger cannot merge an empty sequence. |
| 1002 | -gapopen is a finite number between 0.0 and 100.0 in EMBOSS merger. |

## Examples

### Example 1: Dovetail overlap with one mismatch

**User Prompt:**
> Merge two reads that overlap by 20 bases.

**Expected Tool Call:**
```json
{"tool": "merger", "arguments": {"sequenceA": "GATTACAGATTACACCGGTTAACGTACGTTAGC", "sequenceB": "CCGGTTCACGTACGTTAGCAAATTTGGGCCCAAA"}}
```

**Response:**
```json
{"mergedSequence": "gattacagattacaccggttAacgtacgttagcaaatttgggcccaaa", "score": 86, "startA": 14, "startB": 0, "alignedA": "ccggttaacgtacgttagc", "alignedB": "ccggttcacgtacgttagc", "conflicts": [{"positionA": 21, "baseA": "A", "positionB": 7, "baseB": "c", "using": "A"}], "warnings": []}
```

merger prints `# Score: 86.0`, the conflict `21 'A' 7 'c' 'A'` and the merged sequence `gattacagattacaccggttAacgtacgttagcaaatttgggcccaaa`.

## See Also

- [semi_global_align](semi_global_align.md) - ends-free alignment (EndGaps.OverlapSuffix1Prefix2)
