# predict_chromatin_state

Predict chromatin state from histone-modification signal levels.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `predict_chromatin_state` |
| **Method ID** | `EpigeneticsAnalyzer.PredictChromatinState` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Each of six histone marks is binarised at the caller's `presenceThreshold` (a mark is present when its signal is `>=` it; ChromHMM present/absent model, Ernst & Kellis 2012; ChromHMM's own `-g signalthresh` has the same "met or exceeded" meaning and its default 0 means "not used", so **no default is supplied**; the former unsourced 0.5 was removed, audit R3-A7.2),
then the state is called by the selected `method`:

- **`Roadmap18` (default)** — Bayesian decoding of the locus with the **published Roadmap Epigenomics 18-state ChromHMM
  model** (`ChromHmmModel.Roadmap18CoreK27ac`, Roadmap Epigenomics Consortium 2015): the state maximising
  prior(s)·Π P(mark | s) with the model's stationary prior, collapsed to the nine-class summary (an API-level grouping, not part of the Roadmap release: its files publish only mnemonic/description/colour; TssA/TssFlnk* →
  ActivePromoter, Tx/TxWk → Transcribed, EnhG*/EnhA* → ActiveEnhancer, EnhWk → WeakEnhancer, ZNF/Rpts → ZnfRepeats,
  Het → Heterochromatin, TssBiv → BivalentPromoter, EnhBiv → BivalentEnhancer, ReprPC/ReprPCWk → Repressed, Quies →
  LowSignal). Verified over all 64 binary patterns against an independent numpy decode of the model file.
- `Roadmap15` — the same decoding with the 15-state core-marks model (five marks; `h3k27ac` is ignored).

The unsourced hand-written `SignatureTable` rule (39/64 agreement with the 18-state model) was **retired** (R2-A7.3); it is no longer accepted.
H3K9me3 alone is ZNF/Rpts in the 18-state model (posterior 0.4412 vs Het 0.4156).

Read-count tracks should be binarised with the ChromHMM Poisson rules first (C# `BinarizeReadCounts`); the 0/1 calls can then
be passed as signals. Whole-chromosome decoding with the transition matrix is `SegmentChromatinStates` (C# API).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.cs#L1022PredictChromatinState](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.cs#L1022)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `h3k4me3` | number | Yes | H3K4me3 signal (0..1) |
| `h3k4me1` | number | Yes | H3K4me1 signal (0..1) |
| `h3k27ac` | number | Yes | H3K27ac signal (0..1) |
| `h3k36me3` | number | Yes | H3K36me3 signal (0..1) |
| `h3k27me3` | number | Yes | H3K27me3 signal (0..1) |
| `h3k9me3` | number | Yes | H3K9me3 signal (0..1) |
| `presenceThreshold` | number | Yes | Presence call: a mark is present when its signal is `>=` this value (no default) |
| `method` | string | No | `Roadmap18` (default) or `Roadmap15` |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `state` | string | Predicted chromatin state: ActivePromoter, ActiveEnhancer, WeakEnhancer, Transcribed, Repressed, Heterochromatin, BivalentPromoter, BivalentEnhancer, ZnfRepeats or LowSignal |

## Errors

| Code | Message |
|------|---------|
| 1001 | Histone signal must be in [0, 1] (ArgumentOutOfRangeException) |
| — | `method` is not `Roadmap18` / `Roadmap15` (`ArgumentException`) |

## Examples

### Example 1: Active promoter

**User Prompt:**
> Only H3K4me3 is high — what chromatin state is this?

**Response:**
```json
{ "state": "ActivePromoter" }
```

### Example 2: Bivalent promoter

With both H3K4me3 and H3K27me3 present the model argmax is TssBiv:

**Response:**
```json
{ "state": "BivalentPromoter" }
```

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## See Also

- [annotate_histone_modifications](annotate_histone_modifications.md) — per-interval chromatin state from a single mark
- [find_accessible_regions](find_accessible_regions.md) — accessible chromatin peaks
