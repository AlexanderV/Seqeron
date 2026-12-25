# tetranucleotide_zscores

TETRA (Teeling 2004) tetranucleotide z-scores of a DNA sequence extended by its reverse complement: all 256 words, expected counts from the 2nd-order Markov model. Words with a non-ACGT symbol are not counted.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `tetranucleotide_zscores` |
| **Method ID** | `MetagenomicsAnalyzer.CalculateTetranucleotideZScores` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

TETRA (Teeling et al. 2004) tetranucleotide z-score signature of a sequence.

## Core Documentation Reference

- Source: [MetagenomicsAnalyzer.cs#L1177](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.cs#L1177)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | DNA sequence; join several contigs of one genome with N. |

## Output Schema

| Field | Type |
|-------|------|
| `items[].tetranucleotide` | string |
| `items[].zScore` | number |

## Errors

None: input without a countable word gives 256 zeros.

## Example

**User Prompt:**
> What is the TETRA signature of ACGTACGTTCGA?

**Expected Tool Call:**
```json
{"tool": "tetranucleotide_zscores", "arguments": {"sequence": "ACGTACGTTCGA"}}
```

**Response:**
```json
{"items": [{"tetranucleotide": "ACGT", "zScore": 2.4494897427831783}]}
```

z(ACGT) = (4 - 8/3)/sqrt(8/27) = sqrt(6). The response lists all 256 words; only ACGT is shown.
