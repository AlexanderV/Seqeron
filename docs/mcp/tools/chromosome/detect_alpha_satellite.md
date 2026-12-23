# detect_alpha_satellite

Test whether a sequence is human alpha satellite.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `detect_alpha_satellite` |
| **Method ID** | `ChromosomeAnalyzer.DetectAlphaSatellite` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The sequence is split into monomers as in `decompose_alpha_satellite`. It is alpha satellite when monomers of at least 65 % identity to a
bundled reference consensus cover at least half of it. Works on either strand. Also reported: the best period between 166 and 176 bp, the AT content
and the number of CENP-B boxes on both strands.

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.AlphaSatellite.cs#L290](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.AlphaSatellite.cs#L290)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Sequence (not empty). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `isAlphaSatellite` | boolean | Monomers cover at least half of the sequence. |
| `periodicityScore` | number | Fraction of bases equal to the base one period before. |
| `bestPeriod` | integer | Best period in bp; 0 for a sequence that is too short. |
| `atContent` | number | AT fraction (0-1). |
| `cenpBBoxCount` | integer | CENP-B boxes on both strands. |
| `monomerCount` | integer | Monomers found. |
| `monomerCoverage` | number | Fraction (0-1) of the sequence in monomers. |
| `meanMonomerIdentity` | number \| "NaN" | Mean percent identity to the closest references; `"NaN"` without monomers. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |

## Example

Two monomers:

```json
{
  "sequence": "CATTCTCAGAAAATTCTTTGTGATGATTGAGTTTAACTCACAGAGCTGAACATTCCTTTAGATGGAGCAGTTTCCAAACACACTTTCTGTAGAATCTGCAAGTGGATATTTGGACCTCTCTGAGGATTTCGTTGGAAACGGGATAAACTTCCCAGAACTAAACGGAAGCATTCTGAGAAACTTCTTTGTGATGTTTGCATTCAACTCACAGAGTTGAACCTTGCTTTGATAGTTCAGGTTTCAAACACTCTTTTTGTAGAATCTGCAAGTGGATATTTGGACCACTTTGTGGCCTTCGTTCGAAACGGGTATATCTTCACATCAAACCTAGACAGAAG"
}
```

**Response:**
```json
{
  "isAlphaSatellite": true,
  "periodicityScore": 0.5730994152046783,
  "bestPeriod": 167,
  "atContent": 0.6035502958579881,
  "cenpBBoxCount": 1,
  "monomerCount": 2,
  "monomerCoverage": 1,
  "meanMonomerIdentity": 100
}
```

The consensus monomers W1 and W2 of suprachromosomal family 3.

## References

- [ChromosomeAnalyzer.DetectAlphaSatellite](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.AlphaSatellite.cs#L290)
- [Centromere_Analysis.md](../../../algorithms/Chromosome_Analysis/Centromere_Analysis.md)
