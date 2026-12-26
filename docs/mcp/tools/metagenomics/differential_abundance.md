# differential_abundance

Test for differential taxon abundance between two condition groups.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `differential_abundance` |
| **Method ID** | `MetagenomicsAnalyzer.DifferentialAbundance` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

For every taxon present in either condition (names compared ordinally; absent = 0), computes the
**log2 fold-change** `log2(mean2 / mean1)` (reported in `foldChange`), the Welch t-test p-value
(as R `t.test`) and its Benjamini-Hochberg adjustment over all taxa. A taxon is **significant** when
the p-value (raw, or adjusted with `useAdjustedPValue`) is below `pValueThreshold` **and**
`|log2FC| > 1`. With fewer than two samples in a condition the p-value is 1; for constant data it is
1 for equal and 0 for different means.

`transform` normalises each sample over all taxa of the study before testing: `tss` divides by the
sample total (total-sum scaling); `clr` takes `log2(x + pseudocount) - mean(log2(x + pseudocount))`
(Aitchison 1986; `skbio.stats.composition.clr` divided by ln 2), and `foldChange` is then
`mean(clr2) - mean(clr1)`. For read counts with a sourced compositional test see
[differential_abundance_aldex2](differential_abundance_aldex2.md).

## Core Documentation Reference

- Source: [MetagenomicsAnalyzer.cs#L1791](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.cs#L1791)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `condition1Samples` | AbundanceSample[] | Yes | Per-sample vectors for condition 1. |
| `condition2Samples` | AbundanceSample[] | Yes | Per-sample vectors for condition 2. |
| `pValueThreshold` | number | No | Significance threshold (default 0.05). |
| `useAdjustedPValue` | boolean | No | Judge significance on the adjusted p-value (default false). |
| `alternative` | string | No | Welch alternative about condition 1 relative to condition 2: `two-sided` (default), `greater` (higher mean in condition 1), `less`; as R `t.test`. `foldChange` stays log2(mean2/mean1). |
| `transform` | string | No | `none` (default), `tss` or `clr`. |
| `pseudocount` | number | No | Added before the centred log-ratio (default 0.5); must be positive when a taxon has abundance 0. |

Each `AbundanceSample` wraps an `items` array of `{ name, fraction }`.

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items[].taxon` | string | Taxon name. |
| `items[].foldChange` | number or string | log2 fold-change `log2(mean2/mean1)`; `"Infinity"` / `"-Infinity"` for a taxon absent from condition 1 / 2. |
| `items[].pValue` | number | Welch's t-test p-value. |
| `items[].significant` | boolean | `p < threshold` AND `|log2FC| > 1`. |
| `items[].adjustedPValue` | number | Benjamini-Hochberg adjusted p-value. |

## Errors

Negative, NaN or infinite abundances and duplicate taxon names in a sample are rejected. An empty condition yields no items. An unknown transform, a sample with total 0 under `tss` and a zero abundance with pseudocount 0 under `clr` are rejected.

Arguments that cannot affect the result are rejected (`ArgumentException` naming the parameter): `pseudocount` without `transform` clr.

## Example

**User Prompt:**
> Is taxon T differentially abundant between my two conditions (1,1,1 vs 4,4,4)?

**Response:**
```json
{ "items": [ { "taxon": "T", "foldChange": 2.0, "pValue": 0.0, "significant": true, "adjustedPValue": 0.0 } ] }
```

log2(4/1) = 2; with zero within-group variance and differing means the p-value is 0, so the
taxon is significant.

## References

- [MetagenomicsAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.cs) — `DifferentialAbundance`
- Welch B.L. (1947) Biometrika 34:28.
- Benjamini Y., Hochberg Y. (1995) J. R. Stat. Soc. B 57:289.

## See Also

- [beta_diversity](beta_diversity.md)
- [taxonomic_profile](taxonomic_profile.md)
