# classify_repeat

Classify a repeat sequence against a repeat-element library on both strands (RepeatMasker convention).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `classify_repeat` |
| **Method ID** | `GenomeAnnotator.ClassifyRepeat` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Delegates to `GenomeAnnotator.ClassifyRepeat`, which screens the query for library elements on **both strands**
(RepeatMasker reports "+" and "C" matches) and returns the class of the best match.

- **Exact mode** (no `minScore`): a library element matches when it, or its reverse complement, is contained in the
  query; the longest matching element wins.
- **Scored mode** (`minScore` + `match`, `mismatch`, `gapOpen`, `gapExtend`): Smith-Waterman-Gotoh local alignment
  (`SequenceAligner.LocalAlignAffine`; a gap of length k scores `gapOpen + k·gapExtend`) of the query against every
  element on both strands; the best score ≥ `minScore` (RepeatMasker `-cutoff`) wins, ties go to the longer element,
  then to the first in library order. RepeatMasker's own GC-dependent matrices are not reproduced: the scoring
  scheme and the cutoff are the caller's choice, so there is **no default** for any of the five parameters and all
  must be given together.
- No match: `Simple_repeat` for a perfect tandem repeat (≥ 2 complete copies, whole query) of a primitive A/C/G/T
  motif of 1–6 bp, otherwise `Unknown`.

The library is a list of `{ sequence, repeatClass }` entries (element sequence → class, as in the C# API's
dictionary); element sequences must be unique. The tool takes the library as call input; no repeat library
(RepeatMasker / Dfam) is bundled.

## Core Documentation Reference

- Source: [GenomeAnnotator.cs#L2142](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/GenomeAnnotator.cs#L2142) — exact overload; scored overload at [#L2194](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/GenomeAnnotator.cs#L2194)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `sequence` | string | Yes | — | Repeat sequence to classify (case-insensitive) |
| `repeatDb` | array | Yes | — | `{ sequence, repeatClass }` library entries (unique `sequence`) |
| `minScore` | integer | No | — | Minimum local-alignment score (≥ 1); selects scored mode |
| `match` | integer | With `minScore` | — | Match score |
| `mismatch` | integer | With `minScore` | — | Mismatch score |
| `gapOpen` | integer | With `minScore` | — | Gap-open score |
| `gapExtend` | integer | With `minScore` | — | Gap-extend score |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `repeatClass` | string | Class of the best library match, `Simple_repeat` or `Unknown` |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | repeatDb cannot be null; entries need a sequence and a repeatClass; duplicate element sequence |
| 1001 | minScore is required when scoring parameters are given / match, mismatch, gapOpen and gapExtend are all required with minScore |
| – | minScore < 1 (`ArgumentOutOfRangeException` from the library) |

## Examples

### Example 1: reverse-complement match

Query = reverse complement of the library element `GGCCGGGCGCGGTGGCTCACGCCTGTAATCCCAGCA` (class `SINE/Alu`)
→ `{ "repeatClass": "SINE/Alu" }`.

### Example 2: scored match of a mutated element

One substitution inside the element: exact mode gives `Unknown`; with `minScore` 40 and scoring 2 / -3 / -5 / -2 the
alignment score reaches the cutoff → `{ "repeatClass": "SINE/Alu" }`.

## Performance

- **Time Complexity:** exact O(|library| · |query|); scored O(|library| · |query| · |element|)
- **Space Complexity:** O(|query| · |element|) per alignment

## See Also

- [find_repetitive_elements](find_repetitive_elements.md) - tandem and inverted repeats
