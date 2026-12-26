# differential_abundance_aldex2

ALDEx2 compositional differential abundance between two condition groups.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `differential_abundance_aldex2` |
| **Method ID** | `MetagenomicsAnalyzer.AnalyzeDifferentialAbundanceAldex2` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Port of Bioconductor ALDEx2 1.34.0 (`aldex.clr`, `aldex.ttest`, `aldex.effect`). For each sample,
Monte-Carlo instances of the composition are drawn from Dirichlet(counts + 0.5); each is transformed
to base-2 log-ratios against the chosen denominator; each instance is tested with Welch's t and the
Wilcoxon rank test (paired forms for a paired design); p-values and their Benjamini-Hochberg values are
averaged over the instances. Effect sizes compare the differences between conditions with those within.
Taxa without a read in any sample are left out. The values are Monte-Carlo estimates, reproducible for a
seed; they agree with the R package within its own run-to-run spread.

## Input Schema

| Parameter | Description |
|-----------|-------------|
| `condition1Samples` | Read-count vectors of the samples of condition 1 (at least 2). |
| `condition2Samples` | Read-count vectors of the samples of condition 2 (at least 2). |
| `monteCarloSamples` | Monte-Carlo Dirichlet instances per sample (default 128). |
| `denominator` | Log-ratio denominator (default all = CLR). |
| `paired` | Paired design: sample i of condition 1 pairs with sample i of condition 2. |
| `gamma` | Scale uncertainty of ALDEx2's default scale model; omit for none. No denominator is then used (denominator and denominatorTaxa are rejected). |
| `denominatorTaxa` | Taxa forming the denominator, instead of denominator (a non-default denominator is then rejected). |
| `seed` | Seed of the Monte-Carlo draws (default 1). |

Each `AbundanceSample` wraps an `items` array of `{ name, fraction }`; `fraction` holds the integer read count.

The C# API additionally takes own scale samples (`Aldex2Options.ScaleSamples`, ALDEx2 `gamma` matrix).

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items[].taxon` | string | Taxon name. |
| `items[].medianClr` | number | Median log-ratio over all samples and instances (rab.all). |
| `items[].medianClrCondition1` | number | Median log-ratio of condition 1 (rab.win). |
| `items[].medianClrCondition2` | number | Median log-ratio of condition 2 (rab.win). |
| `items[].differenceBetween` | number | Median difference between conditions, condition 2 minus 1 (diff.btw). |
| `items[].differenceWithin` | number | Median of the largest difference within a condition (diff.win). |
| `items[].effect` | number or string | Median of between / within difference (effect). |
| `items[].effectLow` | number or string | 2.5 % quantile of the effect (effect.low). |
| `items[].effectHigh` | number or string | 97.5 % quantile of the effect (effect.high). |
| `items[].overlap` | number | Expected proportion of the effect distribution crossing 0 (overlap). |
| `items[].welchPValue` | number | Expected Welch (or paired) t-test p-value (we.ep). |
| `items[].welchAdjustedPValue` | number | Expected Benjamini-Hochberg value (we.eBH). |
| `items[].wilcoxonPValue` | number | Expected Wilcoxon p-value (wi.ep). |
| `items[].wilcoxonAdjustedPValue` | number | Expected Benjamini-Hochberg value (wi.eBH). |

## Errors

Fewer than 2 samples in a condition, unequal sample numbers in a paired design, non-integer or negative
counts, fewer than 2 taxa with reads, an unknown denominator, and (as ALDEx2) an `iqlr` / `lvha`
selection of 5 or fewer taxa are rejected.

Arguments that cannot affect the result are rejected (`ArgumentException` naming the parameter): `denominatorTaxa` with `gamma`; a non-default `denominator` with `gamma` or `denominatorTaxa`.

## References

- Fernandes A.D. et al. (2013) PLoS ONE 8:e67019.
- Fernandes A.D. et al. (2014) Microbiome 2:15.
- [MetagenomicsAnalyzer.Compositional.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.Compositional.cs)

## See Also

- [differential_abundance](differential_abundance.md)
