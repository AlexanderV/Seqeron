# fit_spades_coverage_model

SPAdes k-mer coverage model (`GenomicInfoFiller` + `KMerCoverageModel::Fit`): erroneous-connection bound, mean coverage and genome-size estimate from a (k+1)-mer coverage histogram.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `fit_spades_coverage_model` |
| **Method ID** | `SequenceAssembler.FitSpadesKmerCoverageModel` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Port of ablab/spades v3.15.5 `common/modules/coverage_model/kmer_coverage_model.cpp` (`KMerCoverageModel::Fit`), `common/math/smooth.hpp` (`Smooth3RS3R`, Tukey end rule, unsigned arithmetic as `size_t`) and `common/stages/genomic_info_filler.cpp`. The histogram has element `c - 1` = number of k-mer records of coverage `c` (`PHMCoverageFiller`: two records per canonical (k+1)-mer; computed from `reads` and `k` when `histogram` is omitted). The smoothed histogram gives the valley, the first maximum after it (refined by the median of the right side) the start mean and a MAD-based start deviation; an EM loop then alternates the posterior error probabilities (`EStep`) with a Nelder-Mead maximisation (NLopt `LN_NELDERMEAD`, `ftol_rel = xtol_rel = 1e-8`, `maxeval = 5*6*it` except in the last iteration; `nldrmd.c` ported with the same simplex construction, pointer tie-break and stopping rules) of the log-likelihood of the mixture "Pareto-type error component + up to 10 copy-number skew-normal components with zeta-distributed weights". The thresholds: `ecBound` = the first coverage at which the error probability falls below `probabilityThreshold` (adjusted towards the valley), `lowThreshold` = the last coverage above `strongProbabilityThreshold`, `estimatedMean` = the fitted skew-normal mean when the fit converged (0 otherwise), `genomeSize` = half the number of k-mer records from `ecBound` on. `trustedBound` is only set with `useCoverageThreshold` (`trusted_bound` = the low threshold when converged and `coverageThreshold = 0`, else `coverageThreshold * (aRL - k) / aRL`).

`fitted = false` (all values 0) where SPAdes stops with *Invalid kmer coverage histogram* (at most 10 coverage values) or would read outside its arrays. **Numerics:** the oracle `spades_covmodel_oracle.py` uses the real NLopt library and scipy's zeta / skew-normal; the port agrees on `ecBound`, `lowThreshold`, `genomeSize` and `converged` in all 126 rows and on the mean to 1e-5 in all but 2 rows (4th digit; the simplex is chaotic in the last bits of the objective).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.SpadesCoverageModel.cs#L89](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.SpadesCoverageModel.cs#L89)
- Algorithm: [De Bruijn Graph Assembly](../../../algorithms/Assembly/De_Bruijn_Graph_Assembly.md) (section 5.3.4)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `histogram` | array<integer> | No | (k+1)-mer coverage histogram; omitted = computed from `reads` and `k`. |
| `reads` | array<string> | No | Reads for the histogram (when `histogram` is omitted). |
| `k` | integer | No | Graph k for the histogram of the reads (odd >= 3, default 21). |
| `probabilityThreshold` | number | No | `kmer_coverage_model.probability_threshold` (default 0.05). |
| `strongProbabilityThreshold` | number | No | `kmer_coverage_model.strong_probability_threshold` (default 0.999). |
| `useCoverageThreshold` | boolean | No | `kmer_coverage_model.use_coverage_threshold` (default false). |
| `coverageThreshold` | number | No | `kmer_coverage_model.coverage_threshold` (default 10). |
| `averageReadLength` | number | No | Average read length (only with `useCoverageThreshold`; default the mean length of `reads`). |
| `systemNloptStopRule` | boolean | No | x-tolerance test of the Nelder-Mead fit: true (default) = NLopt 2.7.1 as linked by the Debian/Ubuntu spades 3.15.5 build; false = the NLopt bundled with the SPAdes sources. |

## Output Schema

`fitted`, `converged`, `ecBound`, `trustedBound`, `estimatedMean`, `lowThreshold`, `genomeSize`, `meanCoverage`, `sdCoverage`, `histogram`.

`fitted = false` for a histogram of at most 10 values is where `spades-core` aborts (`CHECK_FATAL_ERROR(cov_.size() > 10)`); the SPAdes assembly tools fail there with "Invalid kmer coverage histogram".

## Errors

| Code | Message |
|------|---------|
| — | ArgumentException: neither histogram nor reads given |
| — | ArgumentOutOfRangeException: even or < 3 k (with reads) |

## Examples

Reads of a 3 kb genome at ~60x, `k = 21`: `converged = true`, `ecBound` a small integer (the error/good valley), `estimatedMean` near the (k+1)-mer coverage (test `AssembleDeBruijnSpades_DefaultBounds_AreTheModelFit`).
