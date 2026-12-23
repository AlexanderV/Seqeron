# prosite_expected_matches

Expected number of random matches of a PROSITE pattern.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `prosite_expected_matches` |
| **Method ID** | `ProteinMotifFinder.ExpectedRandomMatches` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Tells how specific a PROSITE pattern is: the number of matches expected by chance in `residueCount` residues with the
Swiss-Prot amino-acid composition. ScanProsite prints the same statistic for a user pattern ("expected random matches in
~ 100'000 sequences (50'000'000 residues)"). Its composition is not published, so its numbers are reproduced to about 15 %.

Set `residueCount` to the length of your protein to judge a hit in that protein. For a pattern with variable gaps every gap
combination counts, so the value is an upper bound for the number of hits reported by
[find_motif_by_prosite](find_motif_by_prosite.md).

## Core Documentation Reference

- Source: [ProteinMotifFinder.cs#L467](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ProteinMotifFinder.cs#L467)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `prositePattern` | string | Yes | PROSITE-format pattern (min length 1) |
| `residueCount` | integer | No | Number of residues searched, ≥ 0 (default 50 000 000, as ScanProsite). Run time grows with it when the pattern has a Kleene star `*` |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `expectedMatches` | number | Expected number of random matches |

## Errors

| Code | Message |
|------|---------|
| 1001 | PROSITE pattern cannot be null or empty |
| 1002 | The pattern is not valid PROSITE syntax |
| 1003 | `residueCount` must not be negative |
| 1004 | A repetition longer than 100000000 residues is not supported |

## Examples

### Example 1: Specific pattern

**User Prompt:**
> How many random hits does S-[DSRHP]-C-A-W give in Swiss-Prot?

**Expected Tool Call:**
```json
{
  "tool": "prosite_expected_matches",
  "arguments": { "prositePattern": "S-[DSRHP]-C-A-W" }
}
```

**Response:**
```json
{ "expectedMatches": 11.513988669272583 }
```
ScanProsite prints 13.

### Example 2: N-glycosylation in one protein

**User Prompt:**
> How many N-glycosylation sites (PS00001) does a random protein of 400 residues have?

**Expected Tool Call:**
```json
{
  "tool": "prosite_expected_matches",
  "arguments": { "prositePattern": "N-{P}-[ST]-{P}", "residueCount": 400 }
}
```

**Response:**
```json
{ "expectedMatches": 1.8239124775687532 }
```
Two hits in such a protein are no evidence for glycosylation.

## Performance

- **Time Complexity:** O(E · R · L) for E pattern elements, R repeat counts and longest match length L; L = `residueCount` with a Kleene star.
- **Space Complexity:** O(L).

## See Also

- [find_motif_by_prosite](find_motif_by_prosite.md) — scan a protein with the pattern (each hit has its own E-value)
- [prosite_to_regex](prosite_to_regex.md) — the pattern as a regular expression
