# Provenance and licence - program sources of `TranscriptomeAnalyzer`

Third-party programs that the code of `TranscriptomeAnalyzer*.cs` follows. Licence files fetched on 2026-12-23 with the User-Agent `Seqeron-review/1.0` from `raw.githubusercontent.com`.

## Code followed

| Project | Licence, copyright | Part followed | C# |
|---------|--------------------|---------------|----|
| SUPPA / SUPPA2, https://github.com/comprna/SUPPA | MIT, Copyright (c) 2014, Gael P. Alamancos | `lib/event.py`, `lib/var_event.py`, `lib/gtf_store.py`, `lib/diff_tools.py`, `lib/tools.py`, `psiCalculator.py`, `psiPerGene.py`: event definitions and identifiers, Ψ, the two `diffSplice` tests | `FindAlternativeSplicingEvents`, `CalculateEventPSI`, `TestDifferentialSplicing`, `TestDifferentialSplicingByRank`, `TestIsoformSwitching` |
| PyDESeq2 0.7.0, https://github.com/scverse/PyDESeq2 | MIT, Copyright (c) 2022 Owkin | details that Love et al. (2014) leaves open: gradient tolerance, limits of the fold-change shrinkage | `TranscriptomeAnalyzer.CountModel.cs`, `.CountDesigns.cs`, `.FoldChangeShrinkage.cs` |

**Changes:** written anew in C#. Deliberate differences from SUPPA (equal flanks of mutually exclusive exons, order-independent merging,
untestable events left out of the correction) and from PyDESeq2 are in the documentation comments and in `docs/algorithms/Transcriptome/`.

## Programs that were only run

DESeq2 1.42.0 (LGPL), limma 3.58.1, edgeR 4.0.16, locfit 1.5-9.8, apeglm 1.24.0 and R 4.3.3 (GPL) served as references for the output; their source was not
read or copied. rMATS (academic and non-profit use only) was neither read nor run: `TestDifferentialSplicingByLikelihoodRatio` follows the
article of Shen S et al. (2014), PNAS 111:E5593.

## Constants of the moderated t-test and of LOWESS

The formulas of `FindDifferentiallyExpressedModerated` and `StatisticsHelper.TrigammaInverse` (start value ½ + 1/x, limits 10⁷ and 10⁻⁶) are
those of Smyth GK (2004), Stat Appl Genet Mol Biol 3:3, https://gksmyth.github.io/pubs/ebayes.pdf. The following are not in the papers and
were measured on the output (`tools/review/oracles/B19/stats_constants_oracle.R`, `diff_trend_oracle.R`):

| Constant | Measured on |
|----------|-------------|
| variances below 10⁻⁵ of the median are raised to it; a median of 0 counts as 1 | limma 3.58.1 `fitFDist` |
| with an infinite d₀ and no trend the prior variance is the unweighted mean of the variances, not exp(ē) as in the paper | limma 3.58.1 `fitFDist` |
| total degrees of freedom at most the sum over all genes | limma 3.58.1 `eBayes` |
| degrees of freedom of the trend spline: 4, 3 (fewer than 30 genes), 2 (fewer than 6) | limma 3.58.1 `fitFDist` |
| `StatisticsHelper.Lowess`: rounding guard 10⁻⁷ of the neighbour count, no refit below 10⁻⁷ of the mean residual | R 4.3.3 `lowess` |

The factors 0.001 and 0.999 of LOWESS are in Cleveland's published routine, https://www.netlib.org/go/lowess.f.

## Licence text

MIT License, as in SUPPA and PyDESeq2:

> MIT License
>
> Copyright (c) <year and holder of the project, as listed above>
>
> Permission is hereby granted, free of charge, to any person obtaining a copy
> of this software and associated documentation files (the "Software"), to deal
> in the Software without restriction, including without limitation the rights
> to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
> copies of the Software, and to permit persons to whom the Software is
> furnished to do so, subject to the following conditions:
>
> The above copyright notice and this permission notice shall be included in all
> copies or substantial portions of the Software.
>
> THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
> IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
> FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
> AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
> LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
> OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
> SOFTWARE.
