# find_motif_by_pattern

Find regex pattern matches in a protein sequence.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `find_motif_by_pattern` |
| **Method ID** | `ProteinMotifFinder.FindMotifByPattern` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Finds all **overlapping** matches of a .NET regular expression in a protein sequence
(case-insensitive). Each match reports its 0-based start/end, the matched
subsequence, the supplied motif name and pattern id, a score and an E-value.
Letters are literal (no `B`/`Z`/`X` ambiguity handling: use `find_motif_by_prosite`). Hits that lie entirely
inside the previous hit are dropped unless `allowIncludes` is set. Zero-width matches are skipped, and patterns
that backtrack catastrophically are matched with a linear-time engine; one that this engine does not support
(back-reference, lookaround) and that exceeds the time budget is an error.

`score` is the information content of the hit in bits, Σ log2(20/k) with k = residues accepted at each position.
`eValue` is the expected number of random occurrences of the hit's element configuration in a sequence of the
same length, (N − L + 1)·Π P with P the summed Swiss-Prot frequency of the accepted residues (one position when
the hit is anchored to a terminus).

## Core Documentation Reference

- Source: [ProteinMotifFinder.cs#L323](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ProteinMotifFinder.cs#L323)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `proteinSequence` | string | Yes | Protein sequence (min length 1) |
| `regexPattern` | string | Yes | .NET regex pattern (min length 1) |
| `motifName` | string | No | Motif display name (default `Custom`) |
| `patternId` | string | No | Pattern identifier (default empty) |
| `noOverlaps` | boolean | No | ps_scan -v: continue after the end of a hit instead of one residue after its start (default false). |
| `allowIncludes` | boolean | No | ps_scan -i: also report hits that lie entirely inside the previous hit (default false). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array | `{ start, end, sequence, motifName, pattern, score, eValue }` |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | Regex pattern cannot be null or empty |

## Examples

### Example 1: Single-residue match

**User Prompt:**
> Find "K" in "MKV".

**Expected Tool Call:**
```json
{
  "tool": "find_motif_by_pattern",
  "arguments": { "proteinSequence": "MKV", "regexPattern": "K", "motifName": "Lys" }
}
```

**Response:**
```json
{ "items": [ { "start": 1, "end": 1, "sequence": "K", "motifName": "Lys" } ] }
```

### Example 2: No match

**User Prompt:**
> Find "W" in "MKV".

**Expected Tool Call:**
```json
{
  "tool": "find_motif_by_pattern",
  "arguments": { "proteinSequence": "MKV", "regexPattern": "W" }
}
```

**Response:**
```json
{ "items": [] }
```

## Performance

- **Time Complexity:** O(n) with a bounded match timeout.
- **Space Complexity:** O(number of matches).

## See Also

- [find_motif_by_prosite](find_motif_by_prosite.md) — PROSITE pattern search
- [find_protein_motifs](find_protein_motifs.md) — built-in PROSITE catalog
