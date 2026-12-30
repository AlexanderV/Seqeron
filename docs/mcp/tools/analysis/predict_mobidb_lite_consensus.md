# predict_mobidb_lite_consensus

MobiDB-lite Consensus.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_mobidb_lite_consensus` |
| **Method ID** | `DisorderPredictor.PredictMobiDbLiteConsensus` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

MobiDB-lite long-disorder consensus: >= 5 of 8 predictors (DisEMBL hot loops and REM465, ESpritz-D/-N/-X, GlobPlot, IUPred long/short) agree, morphology (3), merge of long IDRs, regions >= 20, flavor sub-regions. GlobPlot is always computed; IUPred 1.0 and DisEMBL when their directories are given or the server variables are set; ESpritz-D/-N/-X when the caller's ESpritz directory (MobiDB-lite bin/ESpritz: model_definition, models, atchley) is given or the server variable is set; every score vector can be supplied. Without all eight, force = true is required.

Scores of the eight predictors enter as arrays or are computed (GlobPlot always; IUPred 1.0 and DisEMBL when their directories are configured). The three ESpritz predictors are computed from the caller's copy of the ESpritz model files (`espritzDirectory` or `SEQERON_ESPRITZ_DATA`; BRNN 3.01 forward pass, `DisorderPredictor.PredictEspritz`) unless their scores are supplied. Supplying fewer than eight needs `force`. Locked against `consensus.py` of MobiDB-lite 4.0 (agreement, morphology, merge, regions, sub-regions); on real tool output (alpha-synuclein, p53) the regions are identical to `mobidb_lite`.

## Core Documentation Reference

- Source: [DisorderPredictor.MobiDbLiteConsensus.cs#L93](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.MobiDbLiteConsensus.cs#L93)
- Algorithm: [Disordered_Region_Detection.md](../../../algorithms/ProteinPred/Disordered_Region_Detection.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence. |
| `espritzD` | array or null | No | ESpritz-D per-residue scores (threshold 0.5072). |
| `espritzN` | array or null | No | ESpritz-N per-residue scores (threshold 0.3089). |
| `espritzX` | array or null | No | ESpritz-X per-residue scores (threshold 0.1434). |
| `disemblHotLoops` | array or null | No | Override the DisEMBL hot-loops scores (threshold 0.086). |
| `disemblRem465` | array or null | No | Override the DisEMBL REM465 scores (threshold 0.5). |
| `iupredLong` | array or null | No | Override the IUPred 1.0 long scores (threshold 0.5). |
| `iupredShort` | array or null | No | Override the IUPred 1.0 short scores (threshold 0.5). |
| `globplot` | array or null | No | Override the GlobPlot scores (threshold 0). |
| `iupred1Directory` | string or null | No | Server-side IUPred 1.0 directory; default: environment variable SEQERON_IUPRED1_DATA (optional). |
| `disEmblDirectory` | string or null | No | Server-side DisEMBL source directory; default: environment variable SEQERON_DISEMBL_DATA (optional). |
| `espritzDirectory` | string or null | No | Server-side ESpritz directory (MobiDB-lite bin/ESpritz: model_definition/ensembleD, ensembleN, ensembleX, models, atchley); default: environment variable SEQERON_ESPRITZ_DATA (optional). |
| `force` | boolean | No | Use the available subset of predictors (MobiDB-lite --force). (default false) |
| `threshold` | number | No | Agreement threshold (default 0.625 = 5/8). (default 0.625) |
| `roundScores` | boolean | No | Round scores to 3 decimals before thresholding (MobiDB-lite --round). (default false) |
| `lowComplexityMask` | array or null | No | Per-residue low-complexity mask for the sub-regions; default: SEG. |
| `release` | string | No | MobiDB-lite release for the sub-regions: V4 (default) or V3. (default V4) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `agreement` | number[] | Fraction of used predictors calling each residue disordered |
| `predictorsUsed` | integer | Predictors that entered the agreement |
| `states` | string | Per-residue 1/0 after morphology and merging |
| `regions` | object[] | Consensus IDRs >= 20 residues, 0-based inclusive |
| `subregions` | object[] | Flavor sub-regions >= 10 residues, 0-based inclusive |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | MobiDB-lite consensus: predictor(s) ... missing or of the wrong length; pass force = true to use the available subset |
| 1001 | release must be V3 or V4 |
| — | `threshold` NaN or infinite is rejected (`ArgumentOutOfRangeException`, parameter `threshold`) |

## Examples

### Example 1: Twelve residues, ESpritz scores supplied, forced subset (GlobPlot computed)

**Request:**
```json
{"sequence": "MKVLAAGIVGLL", "espritzD": [0.9, 0.8, 0.7, 0.6, 0.55, 0.6, 0.7, 0.8, 0.9, 0.95, 0.9, 0.8], "espritzN": [0.5, 0.45, 0.4, 0.35, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.5, 0.45], "espritzX": [0.2, 0.18, 0.16, 0.15, 0.1, 0.15, 0.16, 0.18, 0.2, 0.22, 0.2, 0.18], "force": true, "lowComplexityMask": [false, false, false, false, false, false, false, false, false, false, false, false]}
```

**Response:**
```json
{"agreement": [0.75, 0.75, 0.75, 0.75, 0.25, 1, 0.75, 0.75, 1, 0.75, 0.75, 0.75], "predictorsUsed": 4, "states": "111111111111", "regions": [], "subregions": []}
```

## Performance

- **Time Complexity:** O(n) plus the member predictors computed

## See Also

- [disorder_flavor_subregions](disorder_flavor_subregions.md)
- [predict_globplot](predict_globplot.md)
- [predict_iupred1](predict_iupred1.md)
- [predict_disembl](predict_disembl.md)
