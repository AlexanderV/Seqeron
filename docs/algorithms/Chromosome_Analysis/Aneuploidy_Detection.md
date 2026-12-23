# Aneuploidy Detection

| Field | Value |
|-------|-------|
| Algorithm Group | Chromosome Analysis |
| Test Unit ID | CHROM-ANEU-001 |
| Related Projects | N/A |
| Implementation Status | N/A |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Aneuploidy detection estimates abnormal chromosome copy number from sequencing depth and classifies whole-chromosome gains or losses. In this repository, `DetectAneuploidy` aggregates depth into genomic bins, converts the depth ratio relative to a diploid baseline into a log2 ratio and integer copy number, and emits per-bin `CopyNumberState` values; the conversion is the clonal method of `cnvkit call`.[4] `IdentifyWholeChromosomeAneuploidy` then summarizes those states per chromosome and reports the dominant copy number when it differs from the expected one and meets a minimum-fraction threshold, and `IdentifyArmLevelAneuploidy` reports complete and partial gains and losses of the chromosome arms.[5] GC bias can be corrected on request (`binGcContent`); mappability correction and segmentation belong before the call. Standard cytogenetic terms such as nullisomy, monosomy, trisomy, tetrasomy, and pentasomy follow the definitions summarized in the repository sources.[1][3]

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Aneuploidy is the presence of an abnormal number of chromosomes in a cell; in humans the normal diploid complement is 46 chromosomes, and aneuploidy refers to gains or losses of individual chromosomes rather than whole chromosome sets.[1][3]

Standard copy-number terminology used by this document is summarized below.[1]

| Term | Definition | Copy Number |
|------|------------|-------------|
| Nullisomy | Complete absence of a chromosome pair | 0 |
| Monosomy | Single copy instead of a pair | 1 |
| Disomy | Normal two-copy diploid state | 2 |
| Trisomy | Three copies | 3 |
| Tetrasomy | Four copies | 4 |
| Pentasomy | Five copies | 5 |

Examples of human aneuploidies compatible with live birth that appear in the existing repository documentation are listed below.[1]

| Condition | Karyotype | Description |
|-----------|-----------|-------------|
| Down syndrome | 47,XX,+21 or 47,XY,+21 | Trisomy 21 |
| Edwards syndrome | 47,XX,+18 or 47,XY,+18 | Trisomy 18 |
| Patau syndrome | 47,XX,+13 or 47,XY,+13 | Trisomy 13 |
| Turner syndrome | 45,X | Monosomy X |
| Klinefelter syndrome | 47,XXY | Extra X chromosome |

### 2.2 Core Model

The documented biological model is that sequencing depth is proportional to chromosome copy number when a diploid baseline is available. Under that proportional model, a one-copy region is expected to have about half the read depth of a two-copy region, a three-copy region about 1.5 times the depth, and a four-copy region about twice the depth.[2]

With v = log2(depth / baseline), r = copies at the baseline, p = fraction of aberrant cells and x = copies in the normal cells, the mixture is `2^v = p·n/r + (1−p)·x/r`, so `n = (r·2^v − x·(1−p)) / p`, clamped at 0; for p = 1 this is `n = r·2^v`.[4]

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | `medianDepth` is a valid diploid baseline for the sample being analyzed. | Copy-number estimates are systematically shifted because all ratios are computed against the wrong baseline. |
| ASM-02 | Read depth is approximately proportional to copy number over the bins being compared. | Integer copy-number states inferred from depth ratios can be misleading even when the arithmetic is internally consistent. |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Reported bin copy numbers are integers in the range `[0, maxCopyNumber]` (default 10). | The implementation rounds the inferred copy number and caps it before emitting `CopyNumberState`; depths are validated as non-negative. |
| INV-02 | `CopyNumber = min(round(UnroundedCopyNumber), maxCopyNumber)`. | The unrounded value is returned as computed. |
| INV-03 | Whole-chromosome classifications are emitted only for a dominant state that differs from the expected copy number (2 by default) and whose fraction is at least `minFraction`. | Checked before every emission. |
| INV-04 | The calls do not depend on the order of the states. | Counts are order-free, and a tie for the largest count gives no call; the arm-level method sorts by position. |
| INV-05 | An arm-level event covers at least `partialFraction` of its region; `Gain` and `Loss` cover at least `armFraction`. | Checked before every emission. |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `[DetectAneuploidy] depthData` | `IEnumerable<(string Chromosome, int Position, double Depth)>` | required | Depth observations used to infer copy number. | Empty input produces no output. Position ≥ 0, depth finite and ≥ 0. Positions are grouped by `Position / binSize`, and chromosome names are processed independently. |
| `[DetectAneuploidy] medianDepth` | `double` | required | Expected diploid depth baseline. | Finite. `≤ 0` yields no states. |
| `[DetectAneuploidy] binSize` | `int` | `1000000` | Bin width used to aggregate depth values. | Start and end coordinates are emitted as `binIndex * binSize` and `(binIndex + 1) * binSize - 1` (at most `int.MaxValue`). Must be ≥ 1. |
| `[DetectAneuploidy] ploidy` | `int` | `2` | Copies at `medianDepth` (CNVkit `--ploidy`). | ≥ 1 |
| `[DetectAneuploidy] purity` | `double` | `1.0` | Fraction of cells carrying the aberrations (CNVkit `--purity`). | (0, 1] |
| `[DetectAneuploidy] expectedCopyNumbers` | `IReadOnlyDictionary<string, int>?` | `null` | Copies in the normal cells where different from `ploidy`. Used only when `purity < 1`. | ≥ 0 |
| `[DetectAneuploidy] maxCopyNumber` | `int` | `10` | Largest reported copy number. | ≥ 1 |
| `[DetectAneuploidy] binGcContent` | `IReadOnlyDictionary<string, IReadOnlyList<double>>?` | `null` | GC fraction of every bin per chromosome (`CalculateBinGcContent`, same `binSize`). Turns GC correction on. | 0-1 for every occupied bin; NaN = bin left uncorrected |
| `[DetectAneuploidy] gcSpan` | `double` | `0.05` | Fraction of the bins in each local fit. | (0, 1]; must cover ≥ 10 bins |
| `[IdentifyWholeChromosomeAneuploidy] copyNumberStates` | `IEnumerable<CopyNumberState>` | required | Bin-level copy-number states to summarize per chromosome. | Empty input produces no output. States must have equal width. |
| `[IdentifyWholeChromosomeAneuploidy] minFraction` | `double` | `0.8` | Minimum dominant-state fraction required for whole-chromosome classification. | In (0, 1]. |
| `[IdentifyWholeChromosomeAneuploidy] expectedPloidyLevel` | `int` | `2` | Normal copies of a chromosome. | ≥ 1 |
| `[IdentifyWholeChromosomeAneuploidy] expectedCopyNumbers` | `IReadOnlyDictionary<string, int>?` | `null` | Normal copies of chromosomes that differ, e.g. chrX = 1, chrY = 1 (male) or chrY = 0 (female). | ≥ 0; exact names |
| `[IdentifyArmLevelAneuploidy] copyNumberStates` | `IEnumerable<CopyNumberState>` | required | Bins or segments of any width. | Must not overlap |
| `[IdentifyArmLevelAneuploidy] centromeres` | `IReadOnlyDictionary<string, (int Start, int End)>?` | `null` | Centromere per chromosome, 0-based, end exclusive (UCSC `cytoBand`, `acen`). Without one only the whole chromosome is assessed. | 0 ≤ Start ≤ End |
| `[IdentifyArmLevelAneuploidy] expectedPloidyLevel, expectedCopyNumbers` | as above | `2`, `null` | Normal copies. Taylor et al. use the tumour ploidy, rounded. | as above |
| `[IdentifyArmLevelAneuploidy] armFraction, partialFraction` | `double` | `0.8`, `0.2` | Smallest part of the region altered in a complete and in a partial event.[5] | 0 < partial ≤ arm ≤ 1 |
| `[IdentifyArmLevelAneuploidy] maxInterruption` | `double` | `0.2` | Largest unaltered share of a joined segment.[5] | [0, 1) |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `CopyNumberState.Chromosome` | `string` | Chromosome name copied from the grouped input. |
| `CopyNumberState.Start` | `int` | Inclusive bin start coordinate computed from the integer bin index and `binSize`. |
| `CopyNumberState.End` | `int` | Inclusive bin end coordinate computed as `(binIndex + 1) * binSize - 1`. |
| `CopyNumberState.CopyNumber` | `int` | Rounded, capped copy-number estimate for the bin. |
| `CopyNumberState.LogRatio` | `double` | `log2(meanDepth / medianDepth)` for the bin; −∞ for zero depth (JSON string `"-Infinity"`). |
| `CopyNumberState.UnroundedCopyNumber` | `double` | Copy number before rounding and capping (CNVkit `absolute_clonal`[4]); its distance from `CopyNumber` shows how well the bin fits the call. |
| `WholeChromosome.Chromosome` | `string` | Chromosome whose dominant bin-level state satisfied `minFraction`. |
| `WholeChromosome.CopyNumber` | `int` | Dominant copy number for that chromosome. |
| `WholeChromosome.Type` | `string` | Term for the absolute copy count, shared with `AnalyzeKaryotype`: `Nullisomy`, `Monosomy`, `Disomy`, `Trisomy`, `Tetrasomy`, `Pentasomy`, `Polysomy (N copies)`. |
| `ArmLevelAneuploidy.Region` | `string` | `p`, `q` or `whole`. |
| `ArmLevelAneuploidy.Type` | `string` | `Gain`, `Loss`, `PartialGain`, `PartialLoss`. |
| `ArmLevelAneuploidy.Start`, `End` | `int` | Joined segment, both ends included. |
| `ArmLevelAneuploidy.CopyNumber` | `int` | Copy number of most altered bases in the segment. |
| `ArmLevelAneuploidy.Fraction` | `double` | Bases with a state in the segment / in the region. |

### 3.3 Preconditions and Validation

The methods check their arguments when called, not on enumeration, and throw `ArgumentNullException`, `ArgumentOutOfRangeException` or `ArgumentException` for values outside the constraints above. A NaN, infinite or negative depth is an error: converted to an integer it would read as copy number 0. An empty input or `medianDepth <= 0` gives no states.

## 4. Algorithm

### 4.1 High-Level Steps

1. Materialize `depthData` and stop immediately if the sequence is empty or `medianDepth <= 0`.
2. Group observations by chromosome, then group each chromosome into bins using integer division by `binSize`.
3. For each bin, average the depth values, compute a log2 ratio against `medianDepth`, convert that ratio to an integer copy number (`CopyNumberMath.Log2RatioToAbsolute`, half-to-even rounding), and cap it.
4. Emit one `CopyNumberState` per chromosome/bin pair in ascending bin order within each chromosome.
   With `binGcContent`, first replace each non-zero mean depth *d* by *d* / exp(f(GC)) × *m*: f is the LOWESS curve of ln *d* against
   GC over the bins of all chromosomes (`lowess.gc` of Baslan et al.[6]; R `lowess` with `delta = 0`), *m* the median depth of these
   bins (as in Yoon et al.[7]).
5. Group `CopyNumberState` values by chromosome and then by `CopyNumber`.
6. For each chromosome, emit a whole-chromosome classification only when a single dominant copy number differs from the expected one and occupies at least `minFraction` of the bins.
7. For arm-level events, take the states above the expected copy number and those below it separately. In every region (p, q, whole) join
   altered states to the longest segment whose unaltered share is at most `maxInterruption`, and compare its fraction of the region
   with `armFraction` and `partialFraction`. A state across the centromere is split; the centromere itself is not counted.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

The repository implementation uses the following operational rules for each binned depth measurement:

```text
logRatio   = log2(meanDepth / medianDepth)
n          = ploidy * 2^logRatio                                          (purity = 1)
           = max(0, (ploidy * 2^logRatio - x * (1 - purity)) / purity)    (purity < 1; x = normal copies)
copyNumber = min(round(n), maxCopyNumber)
```

The depth-ratio interpretation documented in the original file is summarized below.

| Observed/Expected Ratio | Log2 Ratio | Copy Number |
|------------------------|------------|-------------|
| 0.0 | `-∞` | 0 |
| 0.5 | `-1.0` | 1 |
| 1.0 | `0.0` | 2 |
| 1.5 | `+0.58` | 3 |
| 2.0 | `+1.0` | 4 |
| 2.5 | `+1.32` | 5 |

Whole-chromosome labels are assigned with the following mapping from the dominant bin-level copy number: `0 -> Nullisomy`, `1 -> Monosomy`, `3 -> Trisomy`, `4 -> Tetrasomy`, `5 -> Pentasomy`, `N -> Polysomy (N copies)` above 5, and `2 -> Disomy` where 2 is not the expected number.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `DetectAneuploidy` | `O(n)` | `O(n)` | `n` is the number of input depth observations. Existing repository documentation characterizes the method as linear in the input size. |
| `IdentifyWholeChromosomeAneuploidy` | `O(n)` | `O(n)` | `n` is the number of input `CopyNumberState` values. Existing repository documentation characterizes the method as linear in the input size. |
| `IdentifyArmLevelAneuploidy` | `O(n log n)` | `O(n)` | Sorting; the longest segment itself is found in linear time. |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [ChromosomeAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.cs)

- `ChromosomeAnalyzer.DetectAneuploidy(...)`: bins depth values by chromosome and position, computes `CopyNumberState` outputs, and yields them in chromosome/bin order.
- `ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy(...)`: summarizes per-bin states per chromosome and emits whole-chromosome calls.
- `ChromosomeAnalyzer.IdentifyArmLevelAneuploidy(...)`: arm-level and partial events ([ChromosomeAnalyzer.ArmLevelAneuploidy.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.ArmLevelAneuploidy.cs)).
- `ChromosomeAnalyzer.CalculateBinGcContent(...)`: (G + C) / (A + C + G + T) per bin; NaN for a bin without bases.
- `StatisticsHelper.Lowess(...)` (Infrastructure): R `lowess`.
- `CopyNumberMath.Log2RatioToAbsolute(...)` (Infrastructure): shared CNVkit conversion.

### 5.2 Current Behavior

Output coordinates are the full bin bounds rather than the min/max positions seen in the bin. Bins without observations produce no state, so a chromosome that is absent from the input is not reported as nullisomic. The default `minFraction` of 0.8 is the arm-level cutoff of Taylor et al.[5]

`IdentifyArmLevelAneuploidy` counts only bases with a state, so assembly gaps and bins left out do not lower a fraction. A gain and a loss can be reported for the same region (isochromosome).

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Standard cytogenetic terminology is used for the copy-number states.[1]
- Log2 ratio to copy number, including ploidy, purity and the expected copies of sex chromosomes, as in `cnvkit call -m clonal`.[4]
- Joining of segments and the 80 % and 20 % limits of Taylor et al. for arms.[5]

**Outside this method (use the listed one):**

- Segmentation: `StructuralVariantAnalyzer.SegmentCopyNumber`.
- Focal events and GISTIC-style arm levels: the ONCO-CNA-002 methods of `OncologyAnalyzer`.
- Tumour purity and ploidy estimation: `OncologyAnalyzer` (ONCO-ASCAT-001).

**Repository-specific:**

- `maxCopyNumber`: CNVkit does not cap copy numbers.
- The 0.8 cutoff of Taylor et al. is a fraction of the arm length; here it is a fraction of equal-width bins of the whole chromosome.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Without `expectedCopyNumbers` every chromosome is expected to have `expectedPloidyLevel` copies. | Assumption | A normal male X or Y is reported as a monosomy. | accepted | The sex of the sample is not known to the method; the caller states it. |
| 2 | The arm limits are applied to the sample's own fraction. | Deviation | 95.7 % of 410,358 published TCGA arm calls are the same, no gain is a loss or the reverse. | accepted | Taylor et al. cluster the tumours of a cancer type by start, end and fraction and apply the limits to the cluster mean, which one sample does not have. Details: [evidence](../../Evidence/CHROM-ANEU-001-Evidence.md), section 11. |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Empty input depth data | `DetectAneuploidy` yields no states. | The implementation returns immediately when the materialized input list is empty. |
| `medianDepth <= 0` | `DetectAneuploidy` yields no states. | No ratio can be formed. |
| NaN, infinite or negative depth; negative position; `binSize < 1` | `ArgumentException` / `ArgumentOutOfRangeException`. | Not a measurement; it used to give a false nullisomy, join the first bin, or divide by zero. |
| Zero depth | Copy number 0, `LogRatio` −∞. | `r·2^−∞ = 0`. Leave out assembly gaps. |
| Two copy numbers tie for the largest share | No call. | Neither is dominant; possible only for `minFraction <= 0.5`. |
| Very high depth ratios | Copy number is capped at `maxCopyNumber`. | A capped value means "at least". |
| Ratio below the normal-cell floor (`purity < 1`) | Copy number `0`. | CNVkit clamp (issue #503). |
| Mixed copy numbers on one chromosome | Whole-chromosome output depends on whether the dominant state reaches `minFraction`. | `IdentifyWholeChromosomeAneuploidy` reports only a dominant state at or above the threshold. |
| Alteration of exactly 20 % or 80 % of an arm | Partial, complete. | Both limits are inclusive. |
| Arm without states, or no centromere given | No event for that arm. | Nothing was measured, or the arm is unknown. |
| Overlapping states | `ArgumentException`. | Bases would count twice. |
| Single depth observation in one bin | A single `CopyNumberState` can still be produced. | The implementation averages whatever values are present in the bin and does not require multiple measurements. |

### 6.2 Limitations

The calls are as good as the depths: mappability bias is not corrected, GC bias only on request, bins are called independently, and a wrong baseline shifts every call. A bin near a half-integer copy number can fall on either side.

GC correction needs a whole genome. On a single chromosome, or when an aneuploid chromosome fills a GC range of its own, the curve follows the copy number and removes it; the same happens with a small `gcSpan` and few bins, hence the minimum of 10 bins per fit.

## 7. Examples and Related Material

### 7.3 Related Tests, Evidence, or Documents

- Tests: [ChromosomeAnalyzer_Aneuploidy_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/ChromosomeAnalyzer_Aneuploidy_Tests.cs) — covers `INV-01`, `INV-02`, `INV-03`; [ChromosomeAnalyzer_ArmLevelAneuploidy_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/ChromosomeAnalyzer_ArmLevelAneuploidy_Tests.cs) — `INV-04`, `INV-05`
- Test specification: [CHROM-ANEU-001.md](../../../tests/TestSpecs/CHROM-ANEU-001.md)
- Related algorithms: [Karyotype_Analysis.md](Karyotype_Analysis.md)

## 8. References

1. Wikipedia contributors. 2026. Aneuploidy. Wikipedia. https://en.wikipedia.org/wiki/Aneuploidy
2. Wikipedia contributors. 2026. Copy number variation. Wikipedia. https://en.wikipedia.org/wiki/Copy_number_variation
3. Griffiths AJF, Miller JH, Suzuki DT, Lewontin RC, Gelbart WM. 2000. An Introduction to Genetic Analysis. 7th ed. W. H. Freeman. N/A
4. Talevich E, Shain AH, Botton T, Bastian BC. 2016. CNVkit: genome-wide copy number detection and visualization from targeted DNA sequencing. PLoS Comput Biol 12:e1004873. Code: https://github.com/etal/cnvkit `cnvlib/call.py`.
5. Taylor AM, et al. 2018. Genomic and functional approaches to understanding cancer aneuploidy. Cancer Cell 33:676-689. https://doi.org/10.1016/j.ccell.2018.03.007
6. Baslan T, et al. 2012. Genome-wide copy number analysis of single cells. Nat Protoc 7:1024-1041. https://doi.org/10.1038/nprot.2012.039. The function is also in Ginkgo, `scripts/process.R`.
7. Yoon S, et al. 2009. Sensitive and accurate detection of copy number variants using read depth of coverage. Genome Res 19:1586-1592.
