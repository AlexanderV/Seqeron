# predict_disorder_domains

metapredict domain decomposition of a per-residue disorder score into disordered regions and folded domains.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_disorder_domains` |
| **Method ID** | `DisorderPredictor.PredictDisorderDomains` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

metapredict `predict_disorder_domains`: splits a per-residue disorder score into disordered regions (IDRs) and folded domains (0-based, half-open, complementary): cubic Savitzky-Golay smoothing (window 2 x `minimumIdrSize`, made odd; scipy `interp` edges), clip to [0, 1], threshold, closing of gaps up to `gapClosure` residues, removal of IDRs shorter than `minimumIdrSize`, relaxed re-evaluation (0.75 / 0.35 / 0.25 x threshold) of folded gaps shorter than `minimumFoldedDomain` / 35 / 20 residues, merge of adjacent IDRs. This is `domain_definition.get_domains` of metapredict 3.1.1 (MIT); its pure-Python and Cython implementations give identical results and so does this tool on 160 oracle cases.

Give either `scores` (any predictor; metapredict's `predict_disorder_domains_from_external_scores`) or `sequence` (the metapredict network score of `version`, rounded to 4 decimals in single precision as metapredict's `predict()`, with the network file from `networkPath` or the `SEQERON_METAPREDICT_DATA` environment variable; the weights are third-party trained and not bundled, see [predict_disorder_metapredict](predict_disorder_metapredict.md)). The default threshold is 0.5 for `scores` and the network's own (V1 0.42, V2/V3 0.5) for a `sequence`.

## Core Documentation Reference

- Source: [DisorderPredictor.Metapredict.Domains.cs#L39](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.Metapredict.Domains.cs#L39)
- Algorithm: [Disorder_Prediction.md](../../../algorithms/ProteinPred/Disorder_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string or null | No | Protein sequence of the 20 standard amino acids: scores come from the metapredict network. Exactly one of sequence / scores. |
| `scores` | number[] or null | No | Per-residue disorder scores from any predictor. Exactly one of sequence / scores. |
| `version` | string | No | Network generation for the sequence mode: V1, V2 or V3 (default). |
| `networkPath` | string or null | No | Server-side path to the metapredict network file or directory (sequence mode); default: environment variable SEQERON_METAPREDICT_DATA. |
| `disorderThreshold` | number or null | No | Score above which a residue can belong to an IDR, in [0,1]; default 0.5 for scores, the network's own for a sequence. |
| `minimumIdrSize` | integer | No | Shortest possible IDR, also the smoothing window / 2 (default 12). |
| `minimumFoldedDomain` | integer | No | Gaps shorter than this are re-evaluated with the relaxed threshold (default 50). |
| `gapClosure` | integer | No | Largest gap between two disordered stretches that is closed (default 10). |
| `overrideFoldedDomainMinSize` | boolean | No | Scores mode only: use minimumFoldedDomain instead of the fixed 35 / 20 residue limits. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `scores` | number[] | The per-residue scores that were decomposed |
| `smoothedScores` | number[] | Smoothed, clipped score used for the boundaries |
| `disordered` | {start, end}[] | Disordered regions (0-based, half-open) |
| `folded` | {start, end}[] | Folded domains (0-based, half-open), complementary to `disordered` |
| `threshold` | number | The disorder threshold used |

## Errors

| Code | Message |
|------|---------|
| 1001 | Give exactly one of sequence or scores |
| 1001 | Scores cannot be empty |
| 1001 | Score is not finite |
| 1001 | The disorder threshold must lie in [0, 1] |
| 1001 | Unknown metapredict version: use V1, V2 or V3 |
| 1001 | metapredict network is third-party licensed and not bundled: give networkPath or set SEQERON_METAPREDICT_DATA |
| 1001 | overrideFoldedDomainMinSize applies to the scores mode only |
| 1001 | Invalid amino acid detected |

## Examples

### Example 1: A 30-residue disordered stretch followed by 20 ordered residues

**Request:**
```json
{"scores": [0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1]}
```

**Response** (`smoothedScores` rounded to 6 decimals here):
```json
{"scores": [0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1], "smoothedScores": [0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.941739, 0.962609, 0.964596, 0.949689, 0.919876, 0.877143, 0.823478, 0.76087, 0.691304, 0.61677, 0.539255, 0.460745, 0.38323, 0.308696, 0.23913, 0.176522, 0.122857, 0.080124, 0.050311, 0.035404, 0.051892, 0.073262, 0.096716, 0.119459, 0.138692, 0.151618, 0.15544, 0.147361, 0.124584, 0.084311, 0.023746], "disordered": [{"start": 0, "end": 30}], "folded": [{"start": 30, "end": 50}], "threshold": 0.5}
```

## Performance

- **Time Complexity:** O(n x gapClosure x minimumIdrSize) for n residues (gap-closure passes and the reference's string replacement); plus the network cost for the sequence mode

## See Also

- [predict_disorder_metapredict](predict_disorder_metapredict.md)
- [predict_plddt](predict_plddt.md)
