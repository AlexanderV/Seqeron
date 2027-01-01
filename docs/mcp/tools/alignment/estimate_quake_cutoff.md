# estimate_quake_cutoff

Quake's trusted / untrusted q-mer count cut-off (cov_model_qmer.r): the counts are modelled as a mixture of an error component, gamma(shape.e, scale.e) discretised on integer bins with weight p.e, and true q-mers with a zeta(zp.copy) copy number c in 1..30 and count ~ Normal(c*u.v, c*var.v); the six parameters are fitted by R optim BFGS (a port of vmmin) and the cut-off is the count in [argmax gamma density, 25] on a 0.01 grid whose error/true likelihood ratio is closest to the goal ratio. Large inputs are subsampled deterministically (evenly spaced) instead of random.sample. Fails (InvalidOperationException) when no reliable true-coverage peak exists. integerCounts = Quake --int (cov_model.r: integer counts, Pareto(1, shape) error component on integer bins, histogram-weighted likelihood, BFGS maxit 5000, cut-off = smallest integer in 1..40 whose error/true ratio is below the goal). kmers (same length as counts) = Quake --gc: a separate cut-off for every AT count 1..k-1 (model_q_gc_cutoffs, 15000 counts per bin; atCutoffs holds the k+1 values of cutoffs.gc.txt, cutoff and the model fields are then 0).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `estimate_quake_cutoff` |
| **Method ID** | `SequenceAssembler.EstimateQuakeCutoff` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.Quake.cs#L220](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.Quake.cs#L220)
- Algorithm: [Error_Correction.md](../../../algorithms/Assembly/Error_Correction.md) section 5.3 (Quake coverage model)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `counts` | array | Yes | Q-mer counts (e.g. from count_qmers); at least a few hundred values for a meaningful fit. |
| `ratio` | integer | No | Likelihood ratio goal of the cut-off (quake.py --ratio). (default: 200) |
| `sampleSize` | integer | No | Maximum number of counts used (cov_model.py samples 30000). (default: 30000) |
| `integerCounts` | boolean | No | Quake `--int`: counts are integers >= 1 and the `cov_model.r` histogram model is fitted (Pareto error component, cut-off = smallest integer in 1..40 below the ratio). (default: false) |
| `kmers` | array | No | Quake `--gc`: the canonical k-mer of every count (same length as `counts`, all of length k >= 3); one cut-off is fitted per AT count (15000 counts per bin). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `cutoff` | number | Trusted / untrusted count cut-off (a real number, as Quake cutoff.txt). |
| `zetaP` | number | Zeta copy-number parameter. |
| `errorProbability` | number | Mixture weight p.e of the error component. |
| `errorShape` | number | Gamma shape of the error component. |
| `errorScale` | number | Gamma scale of the error component. |
| `mean` | number | Mean u.v of one-copy true q-mer counts. |
| `variance` | number | Variance var.v of one-copy true q-mer counts. |
| `negativeLogLikelihood` | number | Value of the minimised objective. |
| `atCutoffs` | array | `--gc` mode (`kmers` given): the k+1 cut-offs of `cutoffs.gc.txt` indexed by AT count (the other fields are 0); else null. |

## Errors

| Code | Message |
|------|---------|
| 1014 | no counts, a count that is negative, not finite or above 2^31 - 3, sampleSize < 1, an empty AT bin, a count that is not an integer >= 1 in integer mode, or no reliable true-coverage peak (Quake est.cov stop) / non-finite likelihood |

## Examples

### Example 1

**Tool Call:**
```json
{
  "tool": "estimate_quake_cutoff",
  "arguments": {
    "counts": [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 4, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 4, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 4, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 4, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 4, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 4, 14, 15, 16, 17, 17, 18, 18, 19, 19, 19, 20, 20, 20, 20, 21, 21, 21, 22, 22, 23, 23, 24, 25, 26, 14, 15, 16, 17, 17, 18, 18, 19, 19, 19, 20, 20, 20, 20, 21, 21, 21, 22, 22, 23, 23, 24, 25, 26, 14, 15, 16, 17, 17, 18, 18, 19, 19, 19, 20, 20, 20, 20, 21, 21, 21, 22, 22, 23, 23, 24, 25, 26, 14, 15, 16, 17, 17, 18, 18, 19, 19, 19, 20, 20, 20, 20, 21, 21, 21, 22, 22, 23, 23, 24, 25, 26],
    "ratio": 200
  }
}
```

**Response:**
```json
{
  "cutoff": 6.64,
  "zetaP": 15.17381574550092,
  "errorProbability": 0.5151519385159657,
  "errorShape": 1.2559165528825136,
  "errorScale": 0.871721754216627,
  "mean": 19.999998305232715,
  "variance": 8.833543285442687,
  "negativeLogLikelihood": 490.1198006736429
}
```

An error peak at low counts and a true-coverage peak near 20; a real fit uses the full q-mer count histogram of the data set.

