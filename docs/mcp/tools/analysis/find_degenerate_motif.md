# find_degenerate_motif

Find IUPAC-degenerate motif matches in a DNA sequence.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `find_degenerate_motif` |
| **Method ID** | `MotifFinder.FindDegenerateMotif` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Finds all occurrences of a motif expressed with IUPAC ambiguity codes (N, R, Y, S, W, K, M, B,
D, H, V). Each position is matched against the code's base set (e.g. R = A/G, N = A/C/G/T). Every
match reports its 0-based position, the matched (upper-cased) substring, the uppercased pattern, and
a score of 1.0. The pattern is validated: an unknown IUPAC code raises an error.

**Sequence alphabet (review 2026-09 R11).** The sequence may contain the 15 IUPAC DNA codes
(A, C, G, T, R, Y, S, W, K, M, B, D, H, V, N; case-insensitive), so an `N`-containing contig is
scanned instead of rejected. Ambiguity is read from the **motif only**; the sequence is literal,
exactly as Biopython `Bio.SeqUtils.nt_search` (which builds a regex from the motif's
`IUPACData.ambiguous_dna_values`, where `N` = `[GATC]`): a sequence `N` (or any other ambiguity
code) matches no motif position — not even a motif `N`. This differs from the restriction tools
(Bio.Restriction rule: a site `N` is `.` and matches a sequence `N`). Any other character
(`U`, gaps, `X`, whitespace, digits) is rejected with its symbol and position. Pure A/C/G/T input
gives exactly the same result as before.

## Core Documentation Reference

- Source: [MotifFinder.cs#L118](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/MotifFinder.cs#L118)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | DNA sequence, A/C/G/T + IUPAC codes, case-insensitive (min length 1); sequence ambiguity codes never match |
| `motif` | string | Yes | IUPAC motif pattern |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array | Matches: `position, matchedSequence, pattern, score` |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | Invalid IUPAC DNA symbol '…' at position … |
| 1002 | Invalid IUPAC code … in motif pattern |

## Examples

### Example 1: Purine-led motif

**Input:** `{ "sequence": "AGGTAG", "motif": "RGG" }`
→ R = A/G; only position 0 "AGG" matches →
`{ "items": [ { "position": 0, "matchedSequence": "AGG", "pattern": "RGG", "score": 1.0 } ] }`

### Example 2: Wildcard N

**Input:** `{ "sequence": "ACG", "motif": "N" }`
→ matches every position → items at 0, 1, 2.

### Example 3: N-containing contig

**Input:** `{ "sequence": "nnnGAATTCnnnGGATCCNNN", "motif": "GAATTC" }`
→ `{ "items": [ { "position": 3, "matchedSequence": "GAATTC", "pattern": "GAATTC", "score": 1 } ] }`

### Example 4: a sequence N is not matched by a motif N (nt_search rule)

**Input:** `{ "sequence": "ACNGT", "motif": "N" }`
→ items at 0 "A", 1 "C", 3 "G", 4 "T" (position 2, the sequence `N`, is skipped) — Biopython
`nt_search("ACNGT", "N")` = `['[GATC]', 0, 1, 3, 4]`.

## Performance

- **Time Complexity:** O(n · m) for pattern length m. **Space Complexity:** O(matches).

## See Also

- [find_exact_motif](find_exact_motif.md)
- [find_regulatory_elements](find_regulatory_elements.md)
