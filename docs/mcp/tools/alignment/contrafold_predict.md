# contrafold_predict

CONTRAfold 2.02 `contrafold predict` for one RNA sequence: the maximum expected accuracy structure (mode mea, --gamma) or the base-pairing posteriors (mode posteriors, --posteriors CUTOFF); equal to the real program on 111 probe sequences.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `contrafold_predict` |
| **Method ID** | `Seqeron.Genomics.Alignment.ContrafoldProgram.PredictStructure / PredictPosteriors` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The program contrafold of CONTRAfold 2.02 (Do, Woods & Batzoglou 2006, Bioinformatics 22:e90-e98; BSD licence) for ONE sequence with the default parameters of the program (contrafold.params.complementary), exactly as ContrafoldProgram runs it (single-precision inside / outside algorithm of the conditional log-linear model with the polynomial Fast_Exp / Fast_LogExpPlusOne of LogSpace.hpp; the output equals the real program character for character on the 111 probe sequences of B09 F377 / F380). It is the program that mafft --contrafold runs for every sequence. mode 'mea' (the default) = 'contrafold predict in.fa [--gamma G]': the maximum expected accuracy structure (posterior decoding with the sensitivity / specificity trade-off gamma, default 6) as the standard output of the program writes it: '>name', the filtered sequence, '>structure' and the structure in parentheses ('(' ')' '.'), every line ended by a line feed; the result has the sequence and the structure line, no pairs. mode 'posteriors' = 'contrafold predict in.fa --posteriors CUTOFF out': the sparse BPSEQ file of the posterior base-pairing probabilities, one line per nucleotide 'i letter j:p j:p ...' (i, j 1-based, j > i; only the pairs whose posterior probability is at least cutoff, default 0.01, written with six significant digits as the program does); the result has the pairs parsed from that text, no structure. The sequence is read as the data lines of the FASTA file (SStruct::FilterSequence): A, C, G, U are the alphabet, T is read as U and printed as U, every other letter is the unknown symbol that pairs with nothing (printed as n in the case it has), '.' is a gap '-', white space is dropped, the case of the letters is kept. Refusals are those of the program: an empty sequence (after white space is dropped) is 'Zero-length sequence read.', a character that is not a letter, '.' or '-' is 'Unexpected character', a sequence without a single letter is refused (the program would read it as a consensus structure line and then read a sequence that does not exist, undefined behaviour); mode 'mea' needs gamma > 0 (the program asserts it; the program's negative gamma meaning the sweep over 2^-5 ... 2^10 is not offered). Parameters of the other mode are refused instead of being ignored silently (gamma / name with mode 'posteriors', cutoff with mode 'mea'), and so is a cutoff that is not a finite number. The running time grows with the cube of the sequence length in the worst case: the tool has no size cap of its own, as the program has none.

## Core Documentation Reference

- Source: [ContrafoldProgram.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/ContrafoldProgram.cs)
- Algorithm: [Multiple_Sequence_Alignment.md](../../../algorithms/Alignment/Multiple_Sequence_Alignment.md)
- Oracle: [generate_mafft_contrafold_real_oracle.py](../../../../scripts/alignment/generate_mafft_contrafold_real_oracle.py)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | The RNA sequence (the data lines of the FASTA file; white space is dropped). A, C, G, U / T pair; every other letter is the unknown symbol; '.' / '-' is a gap. |
| `mode` | string | No | 'mea' (default): the maximum expected accuracy structure ('contrafold predict in.fa [--gamma G]'); 'posteriors': the base-pairing posteriors ('contrafold predict in.fa --posteriors CUTOFF out'). |
| `gamma` | number | No | Mode 'mea' only: the sensitivity / specificity trade-off --gamma of the program (default 6, must be positive; larger values predict more base pairs). Omit for the default. |
| `cutoff` | number | No | Mode 'posteriors' only: the cutoff of the pair probabilities (--posteriors CUTOFF, default 0.01): only the pairs with a posterior probability at least this value are written. Omit for the default. |
| `name` | string | No | Mode 'mea' only: the text after '>' of the first line of the standard output (the header of the FASTA file; default 'in'). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `mode` | string | The mode that ran: mea or posteriors. |
| `output` | string | The exact text of the program: its standard output (mode mea: '>name', the sequence, '>structure', the structure) or the output file (mode posteriors: one line 'i letter j:p j:p ...' per nucleotide). |
| `sequence` | string | The sequence after the filter of the program (T read as U, white space dropped, '.' as '-', other letters as the unknown symbol n). |
| `structure` | string | Mode mea: the structure in parentheses, one character per nucleotide; null in mode posteriors. |
| `pairs` | array | Mode posteriors: the pairs of the file as {left, right, probability} (1-based, left < right, probability as printed with six significant digits); null in mode mea. |

## Errors

| Code | Message |
|------|---------|
| 1001 | sequence is empty after white space is dropped (Zero-length sequence read.) |
| 1002 | the sequence has a character that is not a letter, '.' or '-' (Unexpected character) |
| 1003 | the sequence has no letter (the program would read it as a consensus structure line) |
| 1004 | gamma is not positive (mode mea; the program asserts it) |
| 1005 | mode is not 'mea' or 'posteriors', a parameter of the other mode is given (gamma / name with posteriors, cutoff with mea), name has a line break, or cutoff is not finite |

## Examples

### Example 1: A hairpin, the maximum expected accuracy structure

**User Prompt:**
> Predict the secondary structure of GGGGAAAACCCC with CONTRAfold.

**Expected Tool Call:**
```json
{"tool": "contrafold_predict", "arguments": {"sequence": "GGGGAAAACCCC"}}
```

**Response:**
```json
{"mode": "mea", "output": ">in\nGGGGAAAACCCC\n>structure\n((((....))))\n", "sequence": "GGGGAAAACCCC", "structure": "((((....))))", "pairs": null}
```

The tool returns the text of `contrafold predict` (mode mea, gamma 6) and the structure line; mode `posteriors` returns the posterior file and the parsed pairs.

## See Also

- [pairwise_aligner](pairwise_aligner.md)
- [alignment_operation](alignment_operation.md)
