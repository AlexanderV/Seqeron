# methylation_from_bisulfite

Compute per-cytosine methylation levels from bisulfite sequencing reads.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `methylation_from_bisulfite` |
| **Method ID** | `EpigeneticsAnalyzer.CalculateMethylationFromBisulfite` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Calls methylation from aligned bisulfite reads following Bismark `methylation_call` (Krueger & Andrews 2011; the library is checked
against the unmodified Perl subroutine on 300 genomes / 16,364 calls). On a top-strand read (default) a read `C` at a reference `C` is
a methylated (protected) call and a `T` an unmethylated (converted) call; on a bottom-strand read (`reverseStrand: true`, read shown in
forward orientation) a read `G` at a reference `G` is methylated and an `A` unmethylated, and the site is reported at the forward
position of that `G` with `reverseStrand: true`. Any other base (mismatch, `N`) is ignored. The context (CpG / CHG / CHH) comes from
the reference on the strand that carries the cytosine; cytosines with an incomplete or `N`-containing context are not reported.
`contexts` selects the contexts (default `["CpG"]`). Each covered cytosine reports
`methylationLevel = methylated / (methylated + unmethylated)` and `coverage` = the number of valid calls; uncovered cytosines are
omitted; bases beyond the reference are ignored.

`mergeStrands` pools the two strands of every CpG into one unit (Schultz 2012; Bismark `coverage2cytosine --merge_CpG`, checked on 60
genomes; methylKit `destrand`): position of the top-strand `C`, context `CG`, counts added, a strand measured alone keeps its counts.
`maxStrandDiscordance` (fraction; Bismark `--discordance`/100) leaves out CpGs whose two measured strands differ by more than that;
`mergeChg` also pairs CAG/CTG sites. The non-conversion rate of a control is estimated by
[methylation_profile](methylation_profile.md) (`controlSites`).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.Bisulfite.cs#L32](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.Bisulfite.cs#L32)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `referenceSequence` | string | Yes | Reference DNA sequence (min length: 1) |
| `bisulfiteReads` | array | Yes | Reads as `{ readSequence, startPosition, reverseStrand? }`; at least one |
| `contexts` | string[] | No (default `["CpG"]`) | Any of `CpG`, `CHG`, `CHH` (case-insensitive) |
| `mergeStrands` | boolean | No (default false) | Pool the two strands of each CpG (Bismark `--merge_CpG`) |
| `mergeChg` | boolean | No (default false) | With `mergeStrands`: also pair CHG sites |
| `maxStrandDiscordance` | number | No | With `mergeStrands`: fraction in [0, 1]; discordant CpGs are left out |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `sites[].position` | integer | 0-based CpG position |
| `sites[].type` | string | `CpG` (default), `CHG` or `CHH` |
| `sites[].context` | string | Up-to-3-base context, read 5'→3' on the strand of the cytosine (merged CpG: `CG`) |
| `sites[].reverseStrand` | boolean | `true` for a bottom-strand cytosine (position of the opposite G) |
| `sites[].methylationLevel` | number | methylated / (methylated + unmethylated) |
| `sites[].coverage` | integer | Number of valid C/T calls |

## Errors

| Code | Message |
|------|---------|
| 1001 | Reference sequence cannot be null or empty |
| 1001 | Bisulfite reads cannot be null or empty |
| 1003 | Unknown context (expected CpG, CHG or CHH), or `maxStrandDiscordance` outside [0, 1] |

## Examples

### Example 1: Two CpG sites with mixed methylation

Reference `ACGTACGT` has CpGs at positions 1 and 5. Two reads aligned at 0 — one fully methylated, one
converted at site 5:

**Response:**
```json
{
  "sites": [
    { "position": 1, "type": "CpG", "context": "CGT", "methylationLevel": 1.0, "coverage": 2 },
    { "position": 5, "type": "CpG", "context": "CGT", "methylationLevel": 0.5, "coverage": 2 }
  ]
}
```

### Example 2: Uncovered CpG excluded

A single short read covering only site 1 leaves site 5 uncovered:

**Response:**
```json
{ "sites": [ { "position": 1, "type": "CpG", "context": "CGT", "methylationLevel": 1.0, "coverage": 1 } ] }
```

### Example 3: Bottom-strand reads and strand merging

Reference `ACGTACGT` (CpGs at 1 and 5; bottom-strand cytosines opposite the `G`s at 2 and 6). A top read `ACGTACGT` and a bottom read
`ACATACGT` (`reverseStrand: true`), `mergeStrands: true`: CpG 1 pools the top `C` (methylated) with the bottom `G→A` (unmethylated) =
1 of 2; CpG 5 pools two methylated calls:

```json
{ "sites": [
  { "position": 1, "type": "CpG", "context": "CG", "methylationLevel": 0.5, "coverage": 2, "reverseStrand": false },
  { "position": 5, "type": "CpG", "context": "CG", "methylationLevel": 1.0, "coverage": 2, "reverseStrand": false } ] }
```

## Performance

- **Time Complexity:** O(n + R·L) for reference length n and R reads of length L
- **Space Complexity:** O(n)

## See Also

- [simulate_bisulfite_conversion](simulate_bisulfite_conversion.md) — forward simulation of conversion
- [methylation_profile](methylation_profile.md) — aggregate sites into a profile
