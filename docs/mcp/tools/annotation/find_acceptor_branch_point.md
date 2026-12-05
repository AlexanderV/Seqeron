# find_acceptor_branch_point

Find the branch point upstream of a given 3' acceptor AG.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `find_acceptor_branch_point` |
| **Method ID** | `SpliceSitePredictor.FindAcceptorBranchPoint` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Acceptor-anchored branch-point finder (Gao et al. 2008): the human `yUnAy` consensus (positions -3..+1,
branch adenosine at 0) is searched 18-40 nt upstream of the terminal `G` of the AG (`acceptorAgPosition`,
the `position` reported by [find_acceptor_sites](find_acceptor_sites.md)). Candidates are scored by the
conservation-weighted fraction over the four informative positions (the same weights as
[find_branch_points](find_branch_points.md), which instead scans a free position range); a placement with a
non-ACGTU character is not scored; ties go to the candidate nearest the AG. The pyrimidine (C/U) fraction of the
polypyrimidine tract (branch point +4..+24, before the AG) is reported with the best candidate. When no candidate
reaches `minScore`, or `acceptorAgPosition` is <= 0 or outside the sequence, `found` is `false` (no error).

## Core Documentation Reference

- Source: [SpliceSitePredictor.cs#L679](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/SpliceSitePredictor.cs#L679)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | RNA/DNA pre-mRNA / intron sequence |
| `acceptorAgPosition` | integer | Yes | 0-based index of the terminal G of the acceptor AG |
| `minScore` | number | No | Minimum conservation-weighted score [0,1] to count as found (default 0.5) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `found` | boolean | A candidate reached `minScore` |
| `branchPointPosition` | integer | 0-based index of the branch adenosine; -1 when not found |
| `distanceFromAg` | integer | Nucleotides from the branch adenosine to the AG; 0 when not found |
| `motif` | string | 5-nt `yUnAy` motif (RNA alphabet); empty when not found |
| `score` | number | Conservation-weighted score [0,1]; 0 when not found |
| `polypyrimidineTractFraction` | number | C/U fraction of the tract between branch point and AG |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |

## Examples

### Example 1: Perfect consensus

`GGGG` + `CUAAC` + 20 × `U` + `CAG` (AG terminal G at 31):

**Response:**
```json
{ "found": true, "branchPointPosition": 7, "distanceFromAg": 24, "motif": "CUAAC", "score": 1.0, "polypyrimidineTractFraction": 1.0 }
```

### Example 2: AG outside the sequence

`acceptorAgPosition` = sequence length → `{ "found": false, "branchPointPosition": -1, "distanceFromAg": 0, "motif": "", "score": 0, "polypyrimidineTractFraction": 0 }`.

## Performance

- **Time Complexity:** O(1) (fixed 18-40 nt window)
- **Space Complexity:** O(n) for the upper-cased copy

## See Also

- [find_branch_points](find_branch_points.md) — scan a position range for branch-point candidates
- [find_acceptor_sites](find_acceptor_sites.md) — 3' acceptor sites (source of `acceptorAgPosition`)
- [predict_introns](predict_introns.md) — introns with flanking sites and branch points
