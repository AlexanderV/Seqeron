# methylation_profile

Aggregate methylation sites into a global / CpG / CHG / CHH profile.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `methylation_profile` |
| **Method ID** | `EpigeneticsAnalyzer.GenerateMethylationProfile` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Summarises a set of measured methylation sites into per-context **weighted methylation levels**
(Schultz et al. 2012): for each context the level is `Σ(level·coverage) / Σ(coverage)`, i.e. the fraction
of methylated reads over total reads (falling back to an unweighted mean when total coverage is zero).
It also reports the total number of CpG sites, a descriptive count of CpG sites with level ≥ `levelCutoff` (required without a rate; no built-in default since F175), and a
per-position methylation list sorted by position. Levels must lie in [0, 1] and coverage must be non-negative.

With `nonConversionRate` the profile follows Schultz et al. 2012 (Figure 1, Box 1) and Lister et al. 2009: each site with at
least one methylated read (round(level·coverage)) is tested with a binomial test P(X ≥ m | n, nonConversionRate); the p-values of
each context are corrected by Benjamini–Hochberg and a site is methylated when its adjusted p ≤ `fdr` (default 0.01). Weighted
level = Σ methylated reads of passing sites / Σ coverage of all sites (failing sites stay in the denominator and contribute no
methylated reads); `methylatedCpGSites` is the number of CpG sites that passed. Core call:
[EpigeneticsAnalyzer.cs#L794](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.cs#L794).

`controlSites` (measured cytosines of an unmethylated control: lambda spike-in, chloroplast, chrM) supplies the rate instead:
`nonConversionRate = Σ methylated reads / Σ coverage` over the control (methylpy `calculate_non_conversion_rate`; checked on 10 control
sets); give either `nonConversionRate` or `controlSites`. `subtractNonConversionRate` additionally subtracts the rate from every
level of the profile (Schultz 2012: "the estimated non-conversion rate can be subtracted from the mean or weighted methylation
levels"), clamped at 0.

`controlReference` with `controlReads` (bisulfite reads of the unmethylated control, optionally restricted by `controlContexts`)
estimates the rate from reads instead (`EpigeneticsAnalyzer.EstimateNonConversionRate`); it excludes `nonConversionRate` and
`controlSites`.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.cs#L820](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.cs#L820)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sites` | array | Yes | Methylation sites (`position`, `type`, `context`, `methylationLevel`, `coverage`) |
| `nonConversionRate` | number | No | Background rate in [0, 1]; enables the binomial gate (omit for the ungated profile, which then needs `levelCutoff`) |
| `fdr` | number | No (default 0.01) | Benjamini–Hochberg cutoff in (0, 1]; used only with a non-conversion rate |
| `controlSites` | array | No | Unmethylated-control sites; the non-conversion rate is estimated from them (not together with `nonConversionRate`) |
| `subtractNonConversionRate` | boolean | No | Subtract the non-conversion rate from every level of the profile (clamped at 0); needs nonConversionRate, controlSites or controlReads; default false |
| `controlReference` | string or null | No | Reference sequence of an unmethylated control (e.g. lambda); with controlReads, instead of nonConversionRate / controlSites |
| `controlReads` | array or null | No | Bisulfite reads aligned to controlReference; the rate is Σ methylated / Σ informative calls over both strands |
| `controlContexts` | array or null | No | Contexts counted in the control reads: any of CpG, CHG, CHH; default all three |
| `levelCutoff` | number | Required without a rate | Descriptive cut-off in [0, 1] of the CpG count of the ungated profile (`methylatedCpGSites` = CpG sites with level ≥ `levelCutoff`); ignored with a rate / control |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `globalMethylation` | number | Weighted mean over all sites |
| `cpGMethylation` | number | Weighted mean over CpG sites |
| `chgMethylation` | number | Weighted mean over CHG sites |
| `chhMethylation` | number | Weighted mean over CHH sites |
| `totalCpGSites` | integer | Number of CpG sites |
| `methylatedCpGSites` | integer | CpG sites with level ≥ `levelCutoff` (descriptive); with `nonConversionRate`: CpG sites that passed the binomial test |
| `methylationByPosition` | array | Per-position `{ position, level }`, sorted by position |

## Errors

| Code | Message |
|------|---------|
| 1001 | sites cannot be null |
| 1002 | Unknown methylation type '&lt;value&gt;'. |
| 1003 | Methylation level outside [0, 1], negative coverage, no `levelCutoff` for the ungated profile, `levelCutoff` outside [0, 1], `nonConversionRate` outside [0, 1], `fdr` outside (0, 1], control without coverage, both `nonConversionRate` and `controlSites`, or `subtractNonConversionRate` without a rate |

## Examples

### Example 1: Mixed CpG/CHG profile

Two CpG sites (levels 1.0 and 0.0, coverage 10 each) and one CHG site (level 0.5, coverage 4), `levelCutoff` 0.5:

**Response:**
```json
{
  "globalMethylation": 0.5,
  "cpGMethylation": 0.5,
  "chgMethylation": 0.5,
  "chhMethylation": 0.0,
  "totalCpGSites": 2,
  "methylatedCpGSites": 1,
  "methylationByPosition": [
    { "position": 10, "level": 1.0 },
    { "position": 20, "level": 0.0 },
    { "position": 30, "level": 0.5 }
  ]
}
```

### Example 2: Binomial gate

Sites with 1/100 and 50/100 methylated reads, `nonConversionRate` 0.01: P(X ≥ 1) = 0.634 fails, P(X ≥ 50) ≈ 6e-72 passes, so only
50 methylated reads count over 200 reads:

```json
{ "globalMethylation": 0.25, "cpGMethylation": 0.25, "chgMethylation": 0, "chhMethylation": 0,
  "totalCpGSites": 2, "methylatedCpGSites": 1,
  "methylationByPosition": [ { "position": 0, "level": 0.01 }, { "position": 1, "level": 0.5 } ] }
```

### Example 3: Empty input

```json
{ "tool": "methylation_profile", "arguments": { "sites": [], "levelCutoff": 0.5 } }
```

**Response:**
```json
{ "globalMethylation": 0, "cpGMethylation": 0, "chgMethylation": 0, "chhMethylation": 0, "totalCpGSites": 0, "methylatedCpGSites": 0, "methylationByPosition": [] }
```

### Example 4: Rate from control reads

**Request:**
```json
{"sites": [{"position": 10, "type": "CpG", "context": "CG", "methylationLevel": 1.0, "coverage": 100}, {"position": 20, "type": "CpG", "context": "CG", "methylationLevel": 0.5, "coverage": 2}], "controlReference": "ACAGCTTA", "controlReads": [{"readSequence": "ATAGCTTA", "startPosition": 0}, {"readSequence": "ACAGCTTA", "startPosition": 0, "reverseStrand": true}]}
```

**Response:**
```json
{"globalMethylation": 0.9803921568627451, "cpGMethylation": 0.9803921568627451, "chgMethylation": 0, "chhMethylation": 0, "totalCpGSites": 2, "methylatedCpGSites": 1, "methylationByPosition": [{"position": 10, "level": 1}, {"position": 20, "level": 0.5}]}
```

## Performance

- **Time Complexity:** O(n log n) (sort by position; BH sort per context with `nonConversionRate`) for n sites
- **Space Complexity:** O(n)

## See Also

- [methylation_from_bisulfite](methylation_from_bisulfite.md) — produce measured sites from reads
- [find_dmrs](find_dmrs.md) — compare two methylation profiles for DMRs
