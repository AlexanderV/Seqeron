# rehh_scan

rehh scan_hh: iHH of both core alleles, iES, inES and standardised iHS at every marker.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `rehh_scan` |
| **Method ID** | `PopulationGeneticsAnalyzer.ScanRehh` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

A port of rehh 3.2.3 `scan_hh` (Gautier & Vitalis 2012; Klassmann & Gautier 2022): for every marker the EHH of both core alleles, the EHHS (Sabeti 2007, iES) and the normalised EHHS (Tang 2007, inES) are integrated with rehh's `integrate` (area above the limit, interpolated last segment, `scaleGap` as a cap on dx, `maxGap`, border discard). `phased=false` treats consecutive haplotype strings 2i, 2i+1 as the two chromosomes of an individual and uses the core-homozygous individuals (EHH = fraction of individuals homozygous over the window; `limHomoHaplo`). `ihs` is rehh `ihh2ihs`: ln(iHH_first/iHH_second) standardised within frequency bins of the second allele (sample SD). A haplogroup that is wholly missing at a marker is removed as documented in rehh's `update_hap` (rehh's own loop then mishandles the next group; such data sets were excluded from the comparison). Agreement: ~130 random data sets, phased and unphased, ~60000 values vs rehh 3.2.3, agreement to 1e-9 relative.

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.SelectionScans.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.RehhScan.cs) (`ScanRehh`)
- Algorithm doc: [Integrated_Haplotype_Score.md](../../../algorithms/Population_Genetics/Integrated_Haplotype_Score.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `haplotypes` | string[] | Yes | One string per chromosome (two consecutive per individual when phased=false); digits are alleles |
| `positions` | integer[] | Yes | Strictly increasing marker positions |
| `phased` | boolean | No | true (default): phased chromosomes; false: consecutive strings are the two chromosomes of an individual |
| `polarized` | boolean | No | true (default): ancestral `0` versus the most frequent derived allele; false: major versus second-most frequent allele |
| `limEhh` | number | No | EHH limit (default 0.05) |
| `limEhhs` | number | No | EHHS limit (default 0.05) |
| `limHaplo` | integer | No | Stop when fewer chromosomes remain (default 2) |
| `limHomoHaplo` | integer | No | Stop when fewer homozygous chromosomes remain, unphased data (default 2) |
| `scaleGap` | integer \| null | No | Gaps wider than this are integrated as this width; null (default) = no scaling |
| `maxGap` | integer \| null | No | Integration stops at a gap wider than this; null (default) = no limit |
| `discardIntegrationAtBorder` | boolean | No | Null integrals when a curve has not decayed at an edge or crosses `maxGap` (default true) |
| `interpolate` | boolean | No | Integrate the piecewise linear curve down to the limit (default true) |
| `freqBin` | number | No | iHS frequency bin width (default 0.05; 1 or more = number of bins) |
| `minMaf` | number | No | Minor allele frequency limit of the iHS standardisation (default 0.05) |
| `missingAlleles` | string | No | Missing characters (".?") |
| `lowerEhhYBound` | number | No | Lower y bound of the EHH area; default = `limEhh` |
| `lowerEhhsYBound` | number | No | Lower y bound of the EHHS area; default = `limEhhs` |
| `minNhaplo` | integer | No | iHS standardisation: drop markers with fewer evaluated chromosomes for either allele (at least 2) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `markers` | object[] | Per marker: position, freqFirst, freqSecond, nhaploFirst, nhaploSecond, ihhFirst, ihhSecond, ies, ines, ihs (null where undefined) |

## Errors

| Code | Message |
|------|---------|
| 1001 | Lengths differ; positions not strictly increasing; odd number of unphased chromosomes; allele not a digit or missing character; option out of range; freqBin not covering the MAF interval. |

## Examples

### Example 1: Twelve haplotypes, discard off in the library; tool defaults

```json
{"tool": "rehh_scan", "arguments": {"haplotypes": ["111111000001100111", "111110000001110111", "110110100000101010", "111110100000101010", "111111000001110111", "100011000000011010", "111100000001110101", "111100110000111010", "100011000000011010", "111110100000001010", "111111000001110111", "100011100000011010"], "positions": [10000, 11862, 13967, 15352, 17632, 18202, 21103, 51103, 53410, 54529, 56570, 58034, 59554, 61754, 62852, 65299, 66855, 68128], "discardIntegrationAtBorder": false, "freqBin": 0.1}}
```

Response: `{ "markers": [ { "position": 10000, "ihhFirst": 0, "ihhSecond": 4992.25833333333, "ies": 4992.25833333333, "ines": 4992.25833333333, ... } ] }` First marker; rehh `scan_hh` gives the same numbers.

## Performance

- **Time Complexity:** O(N·L) per marker for N chromosomes and L markers to the decay point (rehh_scan, xpehh_scan: per marker, whole panel O(N·L²))
- **Space Complexity:** O(N·L)

## References

- Gautier, M. and Vitalis, R. 2012. rehh. *Bioinformatics* 28:1176-1177.
- Klassmann, A. and Gautier, M. 2022. Detecting selection using extended haplotype homozygosity (EHH)-based statistics in unphased or unpolarized data. *PLoS ONE* 17:e0262024.
- Tang, K., Thornton, K. R. and Stoneking, M. 2007. *PLoS Biology* 5:e171.

## See Also

- [ihs_from_haplotypes](ihs_from_haplotypes.md), [ehh_decay](ehh_decay.md)
