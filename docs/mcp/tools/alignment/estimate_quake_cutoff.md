# estimate_quake_cutoff

Quake's trusted / untrusted q-mer count cut-off (cov_model_qmer.r): the counts are modelled as a mixture of an error component, gamma(shape.e, scale.e) discretised on integer bins with weight p.e, and true q-mers with a zeta(zp.copy) copy number c in 1..30 and count ~ Normal(c*u.v, c*var.v); the six parameters are fitted by R optim BFGS (a port of vmmin) and the cut-off is the count in [argmax gamma density, 25] on a 0.01 grid whose error/true likelihood ratio is closest to the goal ratio. Large inputs are subsampled deterministically (evenly spaced) instead of random.sample. Fails (InvalidOperationException) when no reliable true-coverage peak exists.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `estimate_quake_cutoff` |
| **Method ID** | `SequenceAssembler.EstimateQuakeCutoff` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.Quake.cs#L182](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.Quake.cs#L182)
- Algorithm: [Error_Correction.md](../../../algorithms/Assembly/Error_Correction.md) section 5.3 (Quake coverage model)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `counts` | array | Yes | Q-mer counts (e.g. from count_qmers); at least a few hundred values for a meaningful fit. |
| `ratio` | integer | No | Likelihood ratio goal of the cut-off (quake.py --ratio). (default: 200) |
| `sampleSize` | integer | No | Maximum number of counts used (cov_model.py samples 30000). (default: 30000) |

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

## Errors

| Code | Message |
|------|---------|
| 1014 | no counts, or no reliable true-coverage peak (Quake est.cov stop) / non-finite likelihood |

## Examples

### Example 1

```json
{"tool": "estimate_quake_cutoff", "arguments": {"counts": [1, 1, 1, 2, 2, 3, 18, 19, 20, 20, 21, 22], "ratio": 200}}
```

Illustrative argument shape; a real fit needs the full count histogram (hundreds of q-mer counts with an error peak followed by a true-coverage peak).
