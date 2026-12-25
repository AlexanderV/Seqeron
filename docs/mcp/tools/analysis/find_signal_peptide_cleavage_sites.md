# find_signal_peptide_cleavage_sites

All signal-peptide cleavage sites above a score threshold, best first.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `find_signal_peptide_cleavage_sites` |
| **Method ID** | `ProteinMotifFinder.FindSignalPeptideCleavageSites` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Scores every possible cleavage site with the von Heijne weight matrix and lists those with a score of at least
`minWeight`, best first (equal scores in sequence order). This is the report of EMBOSS `sigcleave`.
[predict_signal_peptide](predict_signal_peptide.md) returns only the best site; use this tool to see how clear the
winner is.

By default the whole chain is scanned, so a site can lie in any hydrophobic segment. Set `searchLength` to 40, the range
of the original paper, to look for a signal peptide only. For bacterial proteins use `prokaryote: true` with
`minWeight: 7.5` (the PSORT threshold).

## Core Documentation Reference

- Source: [ProteinMotifFinder.cs#L1103](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ProteinMotifFinder.cs#L1103)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `proteinSequence` | string | Yes | Protein sequence (min length 1) |
| `prokaryote` | boolean | No | Use the prokaryotic matrix (default false) |
| `minWeight` | number | No | Lowest score of a reported site (default 3.5) |
| `searchLength` | integer | No | Last position that may be the first mature residue, ≥ 1; 40 = von Heijne (1986). Default: whole chain |
| `originalZeroCounts` | boolean | No | Replacement of a zero count at positions −3 and −1: false (default) = 1e-10 (von Heijne 1987, `sigcleave`), true = 1/N with N aligned sequences (von Heijne 1986) |
| `truncatedWindows` | boolean | No | Also score sites with fewer than 13 upstream residues, exactly as `sigcleave` 6.6.0 does (default false). Only to reproduce its report: residue 1 is scored as position −13, so these values do not measure a cleavage site |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array | Sites, best first: `{ cleavagePosition, score, signalSequence, windowSequence }`. `cleavagePosition` is the 1-based first mature residue; `signalSequence` all residues before it; `windowSequence` positions −13..+2. Empty when no site qualifies or the sequence has fewer than 15 residues (without `truncatedWindows`) |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1002 | `searchLength` must be at least 1 |
| 1003 | `minWeight` must be a number (NaN is rejected) |

## Examples

### Example 1: Maltose-binding protein of E. coli

**User Prompt:**
> List the possible cleavage sites of the MalE precursor.

**Expected Tool Call:**
```json
{
  "tool": "find_signal_peptide_cleavage_sites",
  "arguments": { "proteinSequence": "MKIKTGARILALSALTTMMFSASALAKIEEGKLVIWINGDKGYNGLAEVGKKFEKDTGIKVTVEHPD", "prokaryote": true, "minWeight": 7.5 }
}
```

**Response:**
```json
{
  "items": [
    { "cleavagePosition": 27, "score": 15.666796098940056, "signalSequence": "MKIKTGARILALSALTTMMFSASALA", "windowSequence": "ALTTMMFSASALAKI" },
    { "cleavagePosition": 25, "score": 9.563929123140229, "signalSequence": "MKIKTGARILALSALTTMMFSASA", "windowSequence": "LSALTTMMFSASALA" }
  ]
}
```
`sigcleave -prokaryote -minweight 7.5` prints the same two sites, 15.667 and 9.564. The first is the known one.

### Example 2: No site

**User Prompt:**
> Does a poly-aspartate peptide have a cleavage site?

**Expected Tool Call:**
```json
{
  "tool": "find_signal_peptide_cleavage_sites",
  "arguments": { "proteinSequence": "DDDDDDDDDDDDDDDDDDDD" }
}
```

**Response:**
```json
{ "items": [] }
```

## Performance

- **Time Complexity:** O(n) to score, O(k log k) to sort k sites.
- **Space Complexity:** O(n + k · n) (each site carries its signal sequence).

## See Also

- [predict_signal_peptide](predict_signal_peptide.md) — the best site only
- [predict_transmembrane_helices](predict_transmembrane_helices.md) — hydrophobic segments that can imitate a signal peptide
