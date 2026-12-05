# find_repetitive_regions

Identify repetitive regions with the NCBI WindowMasker k-mer-count model.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `find_repetitive_regions` |
| **Method ID** | `GenomeAssemblyAnalyzer.FindRepetitiveRegions` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Port of NCBI WindowMasker's first masking pass (Morgulis et al. 2006; `CSeqMasker::DoMask`). k-mers
(units) are counted over all sequences pooled, on both strands by default (`count(u) = F(u) + F(rc(u))`,
so a self-complementary unit counts twice per occurrence, as in `win_mask_gen_counts.cpp`); a k-mer
containing any non-ACGT symbol is not counted and a window containing one is skipped. A window of
`windowSize` bases (default unit span + 4; step 1) scores the integer mean of its unit counts; score ≥ `minCopies`
(T_threshold) starts or extends a region, score < `extendCopies` (T_extend, default `minCopies`) closes
it. Regions are 0-based inclusive; `copies` is the largest unit count inside the region.
By default (no `minCopies`/`extendCopies`) T_low/T_extend/T_threshold/T_high are the WindowMasker percentile set 90/99/99.5/99.8 of the pooled unit-count distribution; with `minCopies`/`extendCopies` T_threshold/T_extend are those raw counts (explicit count mode, the former default 3). Opt-in (all parameters below): WindowMasker's
percentile derivation (`win_mask_gen_counts.cpp`) — the distribution of counts over the distinct units of both strands
(a non-palindromic unit and its reverse complement are two entries, a palindrome one; counts ≥ 500 share the last bin)
gives each threshold as the smallest count whose cumulative percentage reaches the requested percentile
(`-t_thres_pct 99.5`, `-t_extend_pct 99`, `-t_low_pct 90`, `-t_high_pct 99.8` are the windowmasker defaults) — and the
T_low/T_high unit-score cut-offs of `CSeqMaskerIstatAscii::at` (a unit counted 0 or < T_low times scores
`useMinCount`, default (T_low+1)/2; a unit counted > T_high times scores `useMaxCount`, default T_high). With the
cut-offs active `copies` is the largest unit *score*. The optional merge pass (`mergePass`, below) is the `CSeqMasker::DoMask` merge block of `seq_masker.cpp` (`mitem`, `MergeAvg`, `Merge`; ambiguity unit scores like the rarest unit). Discontiguous (spaced) units are opt-in through `pattern`
(`CSeqMaskerWindowPattern`; see below). The counts are those of the input itself (WindowMasker builds them in a separate `-mk_counts` run).

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.cs#L1554](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.cs#L1554)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequences` | array | Yes | Sequences `{ id, sequence }`. |
| `kmerSize` | integer | No | K-mer size (default 15, > 0; ignored when `pattern` is given). |
| `minCopies` | integer | No | T_threshold as a count (> 0): explicit fixed-count mode. Omitted (default) = WindowMasker's default percentile set `-th 90,99,99.5,99.8` (T_low/T_extend/T_threshold/T_high of the input's own count distribution; verified against the installed `windowmasker`, 336/336 intervals identical on 5 corpora x 40 sequences). `minCopies` or `extendCopies` selects raw counts without T_low/T_high. |
| `windowSize` | integer | No | Window length in bases, ≥ the unit span. Default (omitted) = unit span + 4, the WindowMasker default (`seq_masker.cpp:119`: `window_size = UnitSize() + 4`; 19 for `kmerSize` 15, pattern length + 4 with a `pattern`). |
| `bothStrands` | boolean | No | Count units on both strands (default true, WindowMasker). |
| `extendCopies` | integer | No | T_extend as a count, 1..`minCopies` (default = `minCopies` in count mode); giving it selects count mode. |
| `thresholdPercentile` | number | No | T_threshold as a percentile (0, 100] of the pooled unit-count distribution; replaces `minCopies`. |
| `extendPercentile` | number | No | T_extend as a percentile (0, 100]; replaces `extendCopies`. |
| `lowCount` / `lowPercentile` | integer / number | No | T_low (mutually exclusive); activates the T_low score cut-off. |
| `highCount` / `highPercentile` | integer / number | No | T_high (mutually exclusive); activates the T_high score cut-off. |
| `useMinCount` | integer | No | Score of a unit below T_low (default (T_low+1)/2). |
| `useMaxCount` | integer | No | Score of a unit above T_high (default T_high). |
| `mergePass` | boolean | No | Run the merge pass (`merge_pass`, default false). |
| `mergeCutoffScore` | integer | No | `merge_cutoff_score` (default 50): masked+gap+masked average unit score needed to merge. |
| `absMergeCutoffDistance` | integer | No | `abs_merge_cutoff_dist` (default 8): intervals this close merge unconditionally. |
| `meanMergeCutoffDistance` | integer | No | `mean_merge_cutoff_dist` (default 50): farther intervals are never merged by score. |
| `mergeUnitStep` | integer | No | `merge_unit_step` (default 1, 1..255). |
| `pattern` | string | No | Discontiguous unit mask of `1` (base used) / `0` (base skipped), e.g. `1101` (span 4, unit = bases 0, 1, 3). Unit size = number of `1`s; the window's unit span is the mask length; `kmerSize` is then ignored. The toolkit `pattern` bit set is the same mask inverted (bit i set = position i skipped). |

The merge-pass defaults are those of `win_mask_config.cpp` (the windowmasker command line does not expose them).

**Discontiguous units (`pattern`).** NCBI's `CSeqMasker` accepts a `pattern` (`discontig`) and builds each unit from the
positions whose bit is 0 (`CSeqMaskerWindowPattern::MakeUnit`); a unit with a non-ACGT base at a kept position is invalid, a
skipped position may hold any symbol; the window holds `windowSize − span + 1` units and the merge pass uses the span as unit
size (`CSeqMasker::DoMask`: `unit_size = UnitSize() + BitCount(pattern)`). The toolkit's own `-mk_counts` has no pattern option
and `win_mask_config.cpp` fixes `discontig = false`, so the count table of such units is not produced by the toolkit; this tool counts
a unit over the windows of the sequence and of its reverse-complement strand (strand-pooled; for a mask without `0` this is exactly the
canonical `F(u)+F(rc u)`) and builds the percentile distribution from the distinct observed units. A mask without `0` is the
contiguous unit. With the merge pass and `mergeUnitStep` > 1 the toolkit's pattern window (`CSeqMaskerWindowPatternAmbig`) cannot
advance when a window is cut by the end of the data and `while( window->End() < end )` never terminates; the tool reports that case as an error
(use `mergeUnitStep` 1).

Given percentiles must be ordered low ≤ extend ≤ threshold ≤ high; a derived T_extend must not exceed T_threshold.

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items[]` | array | `{ sequenceId, start, end, copies }`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequences cannot be null |
| 1002 | K-mer size must be positive |
| 1003 | Minimum copies must be positive |
| 1004 | Window size must be positive |
| – | Pattern empty / without `1` / with characters other than `0` and `1`, window shorter than the pattern span, merge pass with `mergeUnitStep` > 1 on a toolkit-non-terminating pattern window (invalid operation); percentile outside (0, 100], count and percentile for the same cut-off, unordered percentiles, derived T_extend > T_threshold (argument errors) |

## Example

`"ACGTACGT"` × 100 (800 bp), `kmerSize = 8`, `windowSize = 50` → one region `[0, 799]`; ACGTACGT is its own reverse complement (199 occurrences × 2 strands), so `copies = 398`.

## References

- Morgulis A. et al. (2006) WindowMasker, Bioinformatics 22:134–141; NCBI C++ Toolkit `src/algo/winmask` (`win_mask_gen_counts.cpp`, `seq_masker_istat_ascii.cpp`, `win_mask_config.cpp`).
- [GenomeAssemblyAnalyzer.FindRepetitiveRegions](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.cs#L1554)
