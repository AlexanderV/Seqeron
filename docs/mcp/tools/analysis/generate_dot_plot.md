# generate_dot_plot

Dot plot of two sequences: exact word matches (EMBOSS `dottup`) or windowed substitution scores (EMBOSS `dotmatcher`).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `generate_dot_plot` |
| **Method ID** | `ComparativeGenomics.GenerateDotPlot` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Generates the coordinates for a **dot plot**: for every shared `wordSize`-mer, a point
`(i, j)` where `i` is the offset in sequence 1 and `j` an occurrence offset in sequence
2. Words are slid along sequence 1 by `stepSize` and located in sequence 2 via a suffix
tree. Diagonal runs of points reveal collinear similarity.

Matching ignores case. As in `dottup`, a word containing `N` (both sequences nucleotide) or `X`
(otherwise) produces no point.

With `windowSize` set the tool runs the `dotmatcher` plot instead: `segments` holds the diagonal
stretches `{ x, y, length }` covered by windows of `windowSize` residue pairs whose `EDNAFULL`
(nucleotide) or `EBLOSUM62` (protein) score reaches `threshold`; `points` is empty. `wordSize`
and `stepSize` are not used in this mode.

## Core Documentation Reference

- Source: [ComparativeGenomics.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ComparativeGenomics.cs) (`GenerateDotPlot`, `GenerateWindowedDotPlot`)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence1` | string | Yes | Sequence 1 (min length 1) |
| `sequence2` | string | Yes | Sequence 2 (min length 1) |
| `wordSize` | integer | No | Word size (default 10, ≥ 1) |
| `stepSize` | integer | No | Step size (default 1, ≥ 1) |
| `windowSize` | integer | No | Window length; selects the windowed-score mode (dotmatcher default 10, ≥ 1) |
| `threshold` | integer | No | Minimum window score in that mode (default 23) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `points` | array | Match coordinates `{ x, y }` (word-match mode; empty otherwise) |
| `segments` | array or null | Windowed-score segments `{ x, y, length }`; null in word-match mode |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |

## Examples

### Example 1: Repeated word matches

**User Prompt:**
> Dot plot of "ATGCATGC" against itself, word 4, step 4.

**Expected Tool Call:**
```json
{
  "tool": "generate_dot_plot",
  "arguments": { "sequence1": "ATGCATGC", "sequence2": "ATGCATGC", "wordSize": 4, "stepSize": 4 }
}
```

**Response:**
```json
{ "points": [ { "x": 0, "y": 0 }, { "x": 0, "y": 4 }, { "x": 4, "y": 0 }, { "x": 4, "y": 4 } ] }
```
ATGC occurs at offsets 0 and 4 in both sequences.

### Example 2: No shared word

**User Prompt:**
> Dot plot of "ATGC" against "TTTT", word 4.

**Expected Tool Call:**
```json
{
  "tool": "generate_dot_plot",
  "arguments": { "sequence1": "ATGC", "sequence2": "TTTT", "wordSize": 4, "stepSize": 1 }
}
```

**Response:**
```json
{ "points": [] }
```

### Example 3: Windowed score (dotmatcher)

**Expected Tool Call:**
```json
{
  "tool": "generate_dot_plot",
  "arguments": { "sequence1": "ACGTTGCA", "sequence2": "TTTTTTACGTTGCA", "windowSize": 4, "threshold": 20 }
}
```

**Response:**
```json
{ "points": [], "segments": [ { "x": 0, "y": 6, "length": 8 } ] }
```
Threshold 20 = four identical bases (EDNAFULL match 5) in a window of 4.

## Performance

- **Time Complexity:** O(n) suffix-tree build + O((m/step)·(word + occ)).
- **Space Complexity:** O(number of matches).

## See Also

- [find_syntenic_blocks](find_syntenic_blocks.md)
- [calculate_ani](calculate_ani.md)
