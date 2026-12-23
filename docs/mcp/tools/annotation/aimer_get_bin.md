# aimer_get_bin

AIMER get_bin (two-group EM of one bin) (imprinting-like allele-specific methylated regions, Luo et al. 2024).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `aimer_get_bin` |
| **Method ID** | `EpigeneticsAnalyzer.CallAimerBin` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

AIMER get_bin for one genomic bin (Luo et al. 2024): split the reads of the bin into a hyper- and a hypo-methylated group with the paper's EM on the per-read CpG methylation counts (E-step Q = a_j p(x|j)/p(x), M-step m_j = sum Q M / sum Q l, a1 = mean Q; at most 100 cycles). Returns m1, m2, group read counts, pooled level and a1 (null when the bin has <= coverageCutoff informative reads or fewer than minCpGCount CpGs). The sliding of the window and the assignment of reads to bins are done by the caller.

The five get_amr regression coefficients are not published in the paper or its supplement; they are a required input of `aimer_get_amr`
(no built-in default). The sliding of the 300-bp window and the read-to-bin assignment of `get_bin` are not specified by the paper and are done by
the caller. See the EPIGEN-CHROM-001 Evidence for the exact limits and the comparison with the shipped AIMER 0.1.1 example.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.AlleleSpecificMethylation.cs#L259](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.AlleleSpecificMethylation.cs#L259)
- Algorithm: [Chromatin_State_Prediction.md](../../../algorithms/Epigenetics/Chromatin_State_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `chromosome` | string | Yes | Chromosome name |
| `start` | integer | Yes | 0-based bin start |
| `end` | integer | Yes | 0-based exclusive bin end |
| `cpgCount` | integer | Yes | Number of reference CpGs in the bin |
| `reads` | array | Yes | Per-read methylated / unmethylated CpG counts inside the bin |
| `coverageCutoff` | integer | No (default 10) | The bin needs more reads than this |
| `minCpGCount` | integer | No (default 5) | The bin needs at least this many CpGs |
| `m1Init` | number | No (default 0.9) | EM start m1 in (0, 1) (the paper starts randomly) |
| `m2Init` | number | No (default 0.1) | EM start m2 in (0, 1) |
| `alpha1Init` | number | No (default 0.5) | EM start alpha1 in (0, 1) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `bin` | object/null | The bin, or null when it fails the read/CpG filters |
| `diff` | number/null | m2 - m1 (signed) |
| `minorFraction` | number/null | min(group reads) / all reads |


## Errors

| Code | Message |
|------|---------|
| 1001 | reads is null |
| 1003 | end must be greater than start, or an initial m1/m2/alpha1 outside (0, 1) |

## Examples

### Example 1: Imprinted-like bin: hyper- and hypo-methylated reads

**Request:**
```json
{"chromosome": "chr1", "start": 6000, "end": 6300, "cpgCount": 15, "reads": [{"methylated": 4, "unmethylated": 0}, {"methylated": 4, "unmethylated": 0}, {"methylated": 4, "unmethylated": 0}, {"methylated": 4, "unmethylated": 0}, {"methylated": 4, "unmethylated": 0}, {"methylated": 4, "unmethylated": 0}, {"methylated": 0, "unmethylated": 4}, {"methylated": 0, "unmethylated": 4}, {"methylated": 0, "unmethylated": 4}, {"methylated": 0, "unmethylated": 4}, {"methylated": 0, "unmethylated": 4}, {"methylated": 0, "unmethylated": 4}, {"methylated": 3, "unmethylated": 1}, {"methylated": 1, "unmethylated": 3}, {"methylated": 3, "unmethylated": 1}, {"methylated": 1, "unmethylated": 3}]}
```

**Response:**
```json
{"bin": {"chromosome": "chr1", "start": 6000, "end": 6300, "m1": 0.9369205334618299, "m2": 0.06307946653816969, "group1Reads": 8, "group2Reads": 8, "averageMethylation": 0.5, "cpGCount": 15, "alpha": 0.5000000000000001}, "diff": -0.8738410669236603, "minorFraction": 0.5}
```

## Performance

- **Time Complexity:** O(iterations * reads) for `aimer_get_bin`; O(bins log bins) for `aimer_bin_extension`; O(regions * (genes + DMRs + tissue genes)) for `aimer_get_amr`

## See Also

- [aimer_bin_extension](aimer_bin_extension.md)
- [call_peaks](call_peaks.md)
