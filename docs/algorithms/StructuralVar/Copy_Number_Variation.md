# Read-Depth Copy Number Variation Detection

| Field | Value |
|-------|-------|
| Algorithm Group | StructuralVar |
| Test Unit ID | SV-CNV-001 |
| Related Projects | Seqeron.Genomics.Annotation |
| Implementation Status | Implemented (CBS = DNAcopy `segment()` and `segments.p()`; Yoon GC correction when a reference sequence is given, ReadDepth mappability correction when a mappability track is given; see 5.3) |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Copy number variation (CNV) detection from read depth of coverage estimates the copy number of a
genomic region from how many sequencing reads map to it: under the read-depth model the mean depth of
a region is proportional to its copy number [1]. The algorithm summarises a per-position depth track
into non-overlapping fixed-size windows, converts each window's mean depth to a log2 ratio against a
copy-number-neutral reference depth, and converts that ratio to an integer copy number for a diploid
genome [2][3]. Noisy copy-number probe data are segmented with circular binary segmentation (CBS)
[4][5]. GC bias is corrected when the reference sequence is given [1], and
mappability bias when a per-position mappability track is given [8]. Tumour purity, ploidy and sex
chromosomes are handled by `CallCopyNumbers` (CNVkit `call`) [7].

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Massively-parallel sequencing maps reads to a reference. Regions present in more copies in the sample
recruit proportionally more reads, so local read depth (RD) is a quantitative proxy for copy number.
Yoon et al. demonstrated "a linear relationship between coverage and copy number" and used "the
GC-adjusted RD within [fixed-size] windows as a quantitative measurement of genome copy number" [1].
Copy number is then expressed relative to a reference using the log2 ratio, the standard scale for CNV
callers [2][3].

### 2.2 Core Model

Let a window have mean read depth `RD_w` and let the copy-number-neutral reference depth be `RD_ref`.

- **Read depth per window** — "RD was measured by counting the number of mapped reads in [fixed-size]
  windows" [1]; here `RD_w` is the mean of the per-position depths inside the window.
- **log2 ratio** — `log2ratio = log2(RD_w / RD_ref)`. CNVkit defines this against a reference profile:
  `log2_ratio = log2(ncopies / ploidy)` ⇒ `ncopies = ploidy · 2^log2_ratio` [2].
- **Integer copy number** — `CN = round(ploidy · 2^log2ratio)`. CNVkit's pure/round method computes
  `n = r · 2^v` (`r` = reference copies) and rounds to the nearest integer; for a diploid genome
  "the absolute copy number is calculated as 2 * 2^(log2 value)" [2][3].

Reference log2 anchors (diploid), quoted from CNVkit [2][3]:

| Copy number | Ratio | log2 ratio | Interpretation |
|-------------|-------|------------|----------------|
| 1 | 1/2 | log2(1/2) = −1.0 | single-copy loss (deletion) |
| 2 | 2/2 | log2(2/2) = 0.0 | neutral |
| 3 | 3/2 | log2(3/2) = 0.585 | single-copy gain (duplication) |
| 4 | 4/2 | log2(4/2) = 1.0 | amplification |

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Reference depth = overall median of non-zero window means when no baseline is given (Yoon overall median `m` [1]). | The log2=0 anchor shifts; every copy-number call is biased up or down. |
| ASM-02 | Diploid ploidy (2) is the copy-number baseline (CNVkit diploid conversion [2][3]). | Calls are off by the ratio of true to assumed ploidy (e.g. triploid samples mis-scaled). |
| ASM-03 | Read depth is proportional to copy number after mapping (no uncorrected GC/mappability bias) [1]. | Local depth biases masquerade as copy-number change. |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | `RD_w = RD_ref` ⇒ log2 = 0 ⇒ CN = ploidy (2). | `round(2 · 2^0) = 2` [2]. |
| INV-02 | `CN = round(ploidy · 2^log2)`, `log2 = log2(RD_w / RD_ref)`. | CNVkit `_log2_ratio_to_absolute_pure` `n = r·2^v` [2]. |
| INV-03 | `CN ≥ 0` (non-negative integer). | CNVkit clamps `max(0, n)` [2]. |
| INV-04 | CN is monotonically non-decreasing in `RD_w`. | `2·2^log2` is strictly increasing in `RD_w` (log2 increasing) [1][2]. |
| INV-05 | Depth is partitioned into non-overlapping windows of the given size; a trailing partial window is dropped. | Fixed-size read-count windows [1]. |
| INV-06 | A zero-depth window has CN 0 and log2 = −20. | No reads ⇒ no copies [1]; CNVkit writes `NULL_LOG2_COVERAGE = -20` for uncovered bins instead of log2(0) [2]. |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `depthData` | `IReadOnlyList<int>` | required | Per-position read depth along one contig, 0-based. | Non-null; a negative value ⇒ `ArgumentOutOfRangeException`. |
| `windowSize` | `int` | 100 | Positions per non-overlapping window. | > 0 (else `ArgumentOutOfRangeException`). |
| `referenceDepth` | `double?` | null | Neutral reference depth (log2 anchor); null ⇒ overall median of non-zero window means. | Finite and ≥ 0 (else `ArgumentOutOfRangeException`); 0 ⇒ no calls. |
| `chromosome` | `string` | "chr1" | Contig label recorded on each segment. | — |
| `referenceSequence` | `string?` | null | Reference bases of the same positions; enables GC correction `r' = r·m/m_GC` [1]. | Length = `depthData.Count` (else `ArgumentException`). |
| `mappability` | `IReadOnlyList<double>?` | null | Per-position mappability of the same positions (NaN = unknown); enables the ReadDepth correction [8]. `referenceDepth` is then the depth of a fully mappable window. | Length = `depthData.Count` (else `ArgumentException`); values in [0, 1] (else `ArgumentOutOfRangeException`). |
| `minMappability` | `double` | 0.25 | Windows with a lower mean mappability are not reported [8] (ReadDepth's README example uses 0.75). | [0, 1] (else `ArgumentOutOfRangeException`). |
| `logRatios` (`SegmentCopyNumber`) | `IEnumerable<double>` | required | Per-window log2 ratios; window i covers coordinate i. | Non-null; NaN entries are no-calls. |
| `probes` (`SegmentCopyNumber`) | `(Chromosome, Position, LogRatio, BAF)` | required | Copy-number probes, segmented with CBS. | Non-null; non-finite log ratios are ignored. |
| `options` | `CircularBinarySegmentation.Options?` | DNAcopy defaults | alpha 0.01, 10000 permutations, hybrid p-values, min.width 2, seed 0xA5EED, optional undo and outlier smoothing. | Invalid values ⇒ `ArgumentOutOfRangeException`. |
| `weights` | `IReadOnlyList<double>?` | null | One positive weight per probe (weighted CBS). | Count must match (else `ArgumentException`). |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `CopyNumberSegment.Start` / `.End` | `int` | Inclusive 0-based window bounds (`DetectCNV`) or window indices (`SegmentCopyNumber`). |
| `CopyNumberSegment.LogRatio` | `double` | log2(RD_w / RD_ref) (per window) or mean log2 over a merged run. |
| `CopyNumberSegment.CopyNumber` | `int` | `round(2 · 2^LogRatio)`, ≥ 0. |
| `CopyNumberSegment.BAlleleFrequency` | `double` | `NaN` — BAF needs allele-specific data not provided to a depth-only caller. |
| `CopyNumberSegment.ProbeCount` | `int` | Positions in the window (`DetectCNV`) or windows merged (`SegmentCopyNumber`). |

### 3.3 Preconditions and Validation

`depthData` / `logRatios` null ⇒ `ArgumentNullException`; `windowSize ≤ 0` ⇒ `ArgumentOutOfRangeException`.
Coordinates are 0-based with inclusive end. `DetectCNV` drops a trailing partial window (INV-05) and
reports zero-depth windows as CN 0 (INV-06); `SegmentCopyNumber(logRatios)` drops NaN log2 ratios as no-calls.
A negative depth or negative `referenceDepth` ⇒ `ArgumentOutOfRangeException` (a read count cannot be negative).
When the reference depth is 0 (all windows zero), no segments are emitted.

## 4. Algorithm

### 4.1 High-Level Steps

1. Partition `depthData` into `floor(n / windowSize)` non-overlapping full windows; compute each
   window's mean read depth (INV-05).
2. If `mappability` is given, divide each window mean by the window mappability and drop filtered windows
   (5.3) [8]. If `referenceSequence` is given, correct each window by `m / m_GC` (`m` = median of all windows, `m_GC` =
   median of the windows with the same G+C percentage, rounded half up) [1][9]. Then determine the reference depth: the supplied `referenceDepth`, or the overall median of the non-zero
   window means (ASM-01).
3. For each window compute `log2 = log2(RD_w / RD_ref)` (−20 if the window has no reads, INV-06) and
   `CN = round(2 · 2^log2)` (INV-02); emit a `CopyNumberSegment`.
4. (`SegmentCopyNumber`) Convert each log2 ratio to CN with the same rule and merge maximal runs of
   consecutive windows of equal CN into one segment (mean log2, window count as probe count). This is
   CNVkit `call` followed by the `cn` segment filter; it is not change-point detection.
5. (`SegmentCopyNumber(probes)`) Order probes by chromosome and position and run CBS per chromosome
   (`CircularBinarySegmentation`, a port of DNAcopy 1.88.0 `segment()` [4][5][6]): recursive circular
   t statistic, hybrid tail-probability / permutation p-values with sequential stopping, optional
   weights, `smooth.CNA` outlier smoothing and `undo.splits` (`prune`, `sdundo`). One random stream
   (R `set.seed`) is shared by all chromosomes. Each segment reports first/last probe position, mean
   log2, CN, the mirrored-median BAF (CNVkit `_mirrored_baf`) and its probe count.
6. (`IdentifyCNVs`) Segments with CN below / above the normal CN and closed length
   `End − Start + 1 ≥ minLength` become Deletion / Duplication calls (CNVkit `export vcf`); quality and
   supporting reads are the probe count. `minLength` is an optional reporting filter, 0 by default (CNVkit
   `export vcf` has no size filter).

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

Copy-number call rule (diploid): `CN = max(0, round(2 · 2^log2))` [2][3]. Reference baseline: overall
median of non-zero window means [1]. No external scoring tables are required; the only numeric
constants are the diploid ploidy (2) and the literature default window size (100) [1].

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `DetectCNV` | O(n) | O(n / windowSize) | n = depth positions; one pass to sum windows + O(w log w) median over w = windowCount windows (w ≪ n). |
| `SegmentCopyNumber(logRatios)` | O(m) | O(s) | m = log2 ratios; s = longest merged run held for averaging. |
| `SegmentCopyNumber(probes)` | data dependent | O(n) | CBS; the block algorithm and sequential stopping make it near-linear on typical data [5]. |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [StructuralVariantAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/StructuralVariantAnalyzer.cs)

- `StructuralVariantAnalyzer.DetectCNV(depthData, windowSize, referenceDepth, chromosome, referenceSequence,
  mappability, minMappability)`: windowed read-depth → log2 ratio → integer copy number; one segment per full window
  that passes the mappability filter.
- `StructuralVariantAnalyzer.SegmentCopyNumber(probes, options, weights)`: CBS segmentation of probes.
- `StructuralVariantAnalyzer.SegmentCopyNumber(logRatios, chromosome)`: log2-ratio → CN with adjacent
  equal-CN run merging.
- `StructuralVariantAnalyzer.IdentifyCNVs(segments, normalCopyNumber, minLength)`.
- `Seqeron.Genomics.Infrastructure.CircularBinarySegmentation` (canonical CBS),
  `CopyNumberMath.Log2RatioToAbsolute`, `StatisticsHelper.Median`.

### 5.2 Current Behavior

The reference depth, when not supplied, is the overall median of non-zero window means (ASM-01); an
explicit `referenceDepth` overrides it. `DetectCNV` reports `BAlleleFrequency = NaN` (depth only).
This unit performs no substring/pattern search, so the repository suffix tree is not applicable.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Windowed read-depth summary as a copy-number proxy (Yoon et al. 2009 [1]).
- log2 ratio `log2(RD_w / RD_ref)` and integer copy number `round(ploidy · 2^log2)` for a diploid
  genome (CNVkit `_log2_ratio_to_absolute_pure` / calling docs [2][3]).
- GC correction `r' = r·m/m_GC` (Yoon [1]; a window without A/C/G/T or in a class of median 0 is unchanged). G+C
  percentages are rounded to the nearest integer, halves up: the 1 % classes of CNVnator `correctGC` [9].
  CNVnator itself divides by the class mean, uses a Gaussian-fitted global mean and pools classes of 90 % G+C and
  above; here both statistics are Yoon's medians and nothing is pooled.
- Mappability correction of ReadDepth [8] (`rd.mapCorrect`): `M_w` = mean of the known per-position values of the
  window, `r' = r / M_w`; a window with `M_w < minMappability` (default 0.25), `M_w = 0` or no known value is not
  reported and enters neither the GC classes nor the reference median. It runs before the GC correction, the order of
  ReadDepth.
- DNAcopy `segments.p()` and `data.type="binary"` (5.6) [6].
- Non-negative copy number clamp and overall-median baseline (Yoon `m` [1]; CNVkit `max(0,n)` [2]).
- Circular binary segmentation as DNAcopy `segment()` [4][5][6], with identical change points for the
  same data, options and seed. One difference: with `undo.splits="prune"` and a single change point
  left, this library keeps the change point with the smallest residual sum of squares, whereas DNAcopy
  1.88.0 `prune.f` returns the last one it enumerated.

**Not implemented:**

- Subclonal heterogeneity, and CNVkit allele-specific `cn1` / `cn2` (see Oncology ASCAT-like methods).
- CNVkit hard-threshold calling is not repeated here: `OncologyAnalyzer.CallCopyNumber` (autosomal, with purity).

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Reference = overall median of non-zero window means | Assumption | Sets the log2=0 anchor when no baseline is given | accepted | ASM-01; overridable via `referenceDepth` |
| 2 | Diploid ploidy = 2 | Assumption | Scales all copy-number calls | accepted | ASM-02; standard human autosomal baseline [2][3] |

### 5.5 Purity, ploidy and sex (`CallCopyNumbers`)

`CallCopyNumbers(segments, CopyNumberCallOptions)` is CNVkit 0.9.14 `call -m clonal` [7], applied once to
segments that carry the observed log2 ratio. `r` = reference copies, `x` = expected copies, `p` = purity.

| Chromosome | `r` | `x` |
|---|---|---|
| autosome, PAR on X | ploidy | ploidy |
| X | ploidy, or ⌊ploidy/2⌋ with a male reference | female: ploidy; male: ⌊ploidy/2⌋ |
| Y | ⌊ploidy/2⌋ | female: 0; male: ⌊ploidy/2⌋ |
| PAR on Y | 0 | 0 |

- `p = 1`: `n = r·2^v`, where the halved `r` is `ploidy/2` without flooring (`_reference_copies_pure`); log2 and BAF unchanged.
- `p < 1`: `n = max(0, (r·2^v − x(1−p))/p)`; log2 = `log2(max(n/ploidy, 1e-3))`, plus 1 on Y and on X with a male
  reference (`log2_ratios`); BAF = `(b − 0.5(1−p))/p` clamped to [0, 1].
- `CN = round-half-even(n)`. `IdentifyCNVs(segments, options)` compares it with `x` (`export vcf`).
- Without `IsSampleFemale`, X and Y are treated as autosomes (CNVkit would guess the sex from coverage).
- One difference: at `p = 1` with a male reference, CNVkit's pure path ignores `--diploid-parx-genome` for X
  (`r = ploidy/2` inside a PAR); here the PAR stays diploid, as at `p < 1` and as the CNVkit option is documented.
- Verified against `do_call` on 22,500 random segment rows (ploidy 1–5 including 2.5 and 3.7, purity 0.05–1,
  both sexes and references, grch37/grch38): 0 differences in CN, log2 (≤ 4.5e-16), BAF and CNV/no-CNV outside
  the 138 rows of the case above.

### 5.6 Change-point p-values and binary data (DNAcopy `segments.p`, `data.type`)

`Options.PValues` (`SegmentPValueOptions`: alpha 0.05, ngrid 100, tol 1e-6, search.range 100, nperm 1000) ports
`R/segmentp.R`, `src/segmentp.f` and `btailp` (`src/tailprobs.f`). For each pair of adjacent segments of a
chromosome, standardised by the mean of the pair and the standard deviation of its residuals about the segment means
(rounded to 4 decimals, as in the `segment()` output table):

- statistic (`bstat`): `max_{2≤i≤n−2} sqrt(n·S_i² / (i(n−i)))`, `S_i` = partial sum;
- p-value (`pval`): Siegmund (1986) tail approximation, capped at 1; a relative ranking, not an exact CBS p-value;
- confidence limits (`lcl`, `ucl`): type-1 quantiles of the change-point location over `nperm` permutations within
  each side, searching `k ± search.range`. The permutations continue the segmentation's random stream.

The statistic ignores probe weights (as DNAcopy). When neither segment varies, DNAcopy stops with an error; here
statistic and p-value are NaN (MCP: null) and both limits are the change point.

`Options.DataType = ProbeDataType.Binary` (0/1 markers, e.g. LOH; `CNA(data.type="binary")`) uses the arc statistic
`n/(j(n−j)) · (|S| − 0.5)² / (tss/n)` for observed and permuted data; edge-effect removal and tail approximation are
unchanged; segment means are proportions. Stricter than DNAcopy: other values, weights (the reference's weighted
routine ignores the data type) and smoothing are rejected. Binary data are segmented with
`CircularBinarySegmentation.SegmentChromosomes`; `SegmentCopyNumber` rejects them (no copy number or BAF).

Verified against DNAcopy 1.88.0 (R 4.3.3) on 2,787 random single-sample cases (855 binary; hybrid and permutation,
weights, `sdundo`, smoothing, varied `segments.p` parameters): 13,809 segments and 8,275 change points; segments,
statistics and limits identical, p-values within relative 6.2e-13. 213 further cases where `segments.p` stops with
an error were excluded (68 of them checked: all the error above).

**Licence:** DNAcopy is GPL (>= 2) and this repository is MIT; the port (of `segment()` and `segments.p()`) is
flagged for the owner.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Empty `depthData` | Empty result | No window can be formed. |
| Null `depthData` / `logRatios` | `ArgumentNullException` | Input-validation contract. |
| `windowSize ≤ 0` | `ArgumentOutOfRangeException` | A window must have positive size. |
| `windowSize` > length | Empty result | No full window (INV-05). |
| Zero-depth window | CN 0, log2 −20 | INV-06 [1][2]. |
| Window below `minMappability`, of mappability 0 or unknown | Not reported | ReadDepth sets its depth to NA [8]. |
| Window mean = reference | CN = 2 (neutral) | INV-01 [2]. |
| Chromosome too short to split | One segment | DNAcopy [6]. |

### 6.2 Limitations

The mappability track is not computed here (supply it, e.g. from an external mappability tool) and purity/ploidy
are not estimated; `DetectCNV` is per-window (segment its log
ratios with the probe overload). Without a mappability track and a reference sequence the results are unreliable in low-mappability or extreme-GC regions; they are also unreliable for
non-diploid or impure (tumour) samples.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
// Reference depth 100; windows of 4 positions.
int[] depth = { 100,100,100,100,  50,50,50,50,  150,150,150,150 };
var segments = StructuralVariantAnalyzer.DetectCNV(depth, windowSize: 4, referenceDepth: 100).ToList();
// segments[0]: LogRatio 0.0,   CopyNumber 2 (neutral)
// segments[1]: LogRatio -1.0,  CopyNumber 1 (deletion)
// segments[2]: LogRatio 0.585, CopyNumber 3 (duplication)
```

**Numerical walk-through:** window means 100, 50, 150 ⇒ log2(1.0)=0, log2(0.5)=−1, log2(1.5)=0.585 ⇒
`round(2·2^0)=2`, `round(2·2^−1)=1`, `round(2·2^0.585)=round(3.0)=3` [2][3].

### 7.3 Related Tests, Evidence, or Documents

- Tests: [StructuralVariantAnalyzer_DetectCNV_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/StructuralVariantAnalyzer_DetectCNV_Tests.cs) — covers `INV-01`..`INV-06`
- Tests: [CircularBinarySegmentationTests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Core/CircularBinarySegmentationTests.cs) — DNAcopy reference values
- Tests: [CircularBinarySegmentationPValueTests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Core/CircularBinarySegmentationPValueTests.cs) — `segments.p` and binary data
- Evidence: [SV-CNV-001-Evidence.md](../../../docs/Evidence/SV-CNV-001-Evidence.md)
- Related algorithms: [SV_Detection](../StructuralVar/SV_Detection.md)

## 8. References

1. Yoon S, Xuan Z, Makarov V, Ye K, Sebat J. 2009. Sensitive and accurate detection of copy number variants using read depth of coverage. Genome Research 19(9):1586–1592. https://doi.org/10.1101/gr.092981.109 (open access: https://pmc.ncbi.nlm.nih.gov/articles/PMC2752127/)
2. Talevich E, Shain AH, Botton T, Bastian BC. 2016. CNVkit: Genome-Wide Copy Number Detection and Visualization from Targeted DNA Sequencing. PLoS Comput Biol 12(4):e1004873. https://doi.org/10.1371/journal.pcbi.1004873 (source `cnvlib/call.py`: https://raw.githubusercontent.com/etal/cnvkit/master/cnvlib/call.py)
3. CNVkit project. Calling copy number gains and losses (documentation). https://cnvkit.readthedocs.io/en/stable/calling.html (accessed 2026-06-13)
4. Olshen AB, Venkatraman ES, Lucito R, Wigler M. 2004. Circular binary segmentation for the analysis of array-based DNA copy number data. Biostatistics 5(4):557–572. https://doi.org/10.1093/biostatistics/kxh008
5. Venkatraman ES, Olshen AB. 2007. A faster circular binary segmentation algorithm for the analysis of array CGH data. Bioinformatics 23(6):657–663. https://doi.org/10.1093/bioinformatics/btl646
6. Bioconductor DNAcopy 1.88.0 (source package; GPL (>= 2)). https://bioconductor.org/packages/DNAcopy
7. CNVkit 0.9.14 (PyPI; Apache-2.0): `cnvlib/call.py`, `cnvlib/commands.py`, `cnvlib/export.py`, `cnvlib/cnary.py`, `skgenome/genomebuild.py`.
8. Miller CA, Hampton O, Coarfa C, Milosavljevic A. 2011. ReadDepth: a parallel R package for detecting copy number alterations from short sequencing reads. PLoS ONE 6(1):e16327. Code read: github.com/chrisamiller/readDepth `R/rd.mapcorrect.R` (commit 090b3bc; Apache-2.0).
9. Abyzov A, Urban AE, Snyder M, Gerstein M. 2011. CNVnator. Genome Research 21(6):974-984. Code read: github.com/abyzovlab/CNVnator `HisMaker.cpp` `correctGC` / `calcGCcorrection` (commit df36b5c; MIT).
