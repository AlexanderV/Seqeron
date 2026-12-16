# predict_introns

Predict introns by pairing donor and acceptor splice sites.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `predict_introns` |
| **Method ID** | `SpliceSitePredictor.PredictIntrons` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Finds candidate 5' donor and 3' acceptor sites, pairs them into introns whose length falls within
`[minIntronLength, maxIntronLength]` and whose combined score is at least `minScore`, and locates a branch
point where possible. GT-AG / GC-AG introns are classified as **U2** (major spliceosome); an AT-AC or GT-AG intron is
**U12** (minor spliceosome; Burge et al. 1999) when its U12-vs-U2 5' ss log-likelihood ratio (first 12 intron nt) exceeds 7 bits
and its branch-site log-likelihood ratio (UUCCUUAAC-type matrix 8-21 nt upstream of the 3' end) exceeds 0.75 bits. The model and
thresholds are data-derived (IAOD human introns, 5-fold cross-validation: sensitivity 94.0%, specificity 99.993% on 30,000 U2
introns; Moyer et al. 2020, CC-BY; B11 F63). A raw scan can also propose U12-like pairs inside U2 introns (decoy rate: 1.0% of internal
AT/GT sites pass the donor cut-off, 16% of AC/AG sites the branch cut-off). Each intron reports its span, length, flanking sites, optional branch point,
sequence, type, and score.

## Core Documentation Reference

- Source: [SpliceSitePredictor.cs#L1124](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/SpliceSitePredictor.cs#L1124)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | RNA/DNA sequence to analyze |
| `minIntronLength` | integer | No | Minimum intron length (default 60) |
| `maxIntronLength` | integer | No | Maximum intron length (default 100000) |
| `minScore` | number | No | Minimum combined score (default 0.5) |
| `u12MinSiteScore` | number | No | Legacy 0-1 cut-off on the U12 site score `2^b/(1+2^b)`: both the donor and the branch-site log-odds must exceed `log2(p/(1-p))` bits (0 = any site, 1 = no U12 call). Replaces the data-derived thresholds; omitted = data-derived (donor > 7 bits, branch > 0.75 bits). Before F63 the default was 0.75 on a match-fraction scale |
| `u12MinDonorBits` | number | No | Minimum U12-vs-U2 donor log-odds in bits (exclusive); overrides the donor threshold |
| `u12MinBranchBits` | number | No | Minimum U12-vs-U2 branch-site log-odds in bits (exclusive); overrides the branch threshold |
| `u12RequireCompatibleTermini` | boolean | No | Only AU-AC / GU-AG introns can be U12 (default true; Dietrich et al. 1997) |
| `u12Preset` | string | No | `balanced` (default; donor > 7 / branch > 0.75 bits, sensitivity 94%) or `strict` (donor > 9 / branch > 6 bits, sensitivity 78.9%); explicit `u12Min*` values override it |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `introns[].start` / `.end` | integer | Intron span |
| `introns[].length` | integer | Intron length |
| `introns[].donorSite` / `.acceptorSite` | object | Flanking splice sites |
| `introns[].branchPoint` | object \| null | Branch point when found |
| `introns[].sequence` | string | Intron sequence |
| `introns[].type` | string | `U2` (GT-AG) or `U12` |
| `introns[].score` | number | Combined score |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |

## Examples

### Example 1: GT-AG intron classified U2

A two-exon sequence with a `GUAAGU`…`CAG` intron ≥ 60 nt yields a `U2` intron whose sequence starts `GU`
and ends `AG`.

### Example 2: All candidates below minimum length

Raising `minIntronLength` above every candidate length yields no introns:

**Response:**
```json
{ "introns": [] }
```

## Performance

- **Time Complexity:** O(D·A) for D donors and A acceptors
- **Space Complexity:** O(k) for k introns

## See Also

- [find_donor_sites](find_donor_sites.md) / [find_acceptor_sites](find_acceptor_sites.md) — the paired sites
- [predict_gene_structure](predict_gene_structure.md) — full exon/intron structure
