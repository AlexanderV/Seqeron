# Loss of Heterozygosity (HRD-LOH)

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology |
| Test Unit ID | ONCO-LOH-001 |
| Related Projects | Seqeron.Genomics.Oncology |
| Implementation Status | Production |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Loss of heterozygosity (LOH) occurs when a heterozygous germline locus retains only one parental allele in the tumour: the minor-allele copy number drops to zero while the major allele is retained. This unit detects LOH regions from allele-specific copy-number segments and computes the **HRD-LOH genomic-scar score** — the number of LOH regions longer than 15 Mb that do not span a whole chromosome [1][2]. That count is one of the three components of the composite HRD score (with TAI and LST). The algorithm is specification-driven and exact: it reproduces the segment-counting rule of the scarHRD reference implementation [2], itself based on Abkevich et al. (2012) [1].

## 2. Scientific / Formal Basis

### 2.1 Domain Context

In a normal diploid genome a heterozygous SNP has both parental alleles (allele-specific copy numbers 1|1). Homologous-recombination-deficient (HRD) tumours accumulate genomic scars; one scar type is intermediate-size LOH. Abkevich et al. (2012) found that LOH regions of "intermediate size" (longer than 15 Mb but shorter than a whole chromosome) are strongly associated with BRCA1/2 deficiency, whereas whole-chromosome LOH is not — it is thought to arise through a competing mechanism not involving double-strand breaks [1].

### 2.2 Core Model

Given allele-specific copy-number segments, each with major-allele copy number `cn_major` and minor-allele copy number `cn_minor`:

- A segment is **LOH** iff `cn_minor == 0 AND cn_major != 0` (the minor allele is lost while the major allele is retained; a homozygous deletion `cn_major == 0` is excluded) [2].
- A chromosome is **whole-chromosome LOH** iff every one of its segments has `cn_minor == 0`; its regions are excluded [1][2].
- The **HRD-LOH score** is the number of LOH regions whose length (`end − start`) is strictly greater than `15,000,000` bp, after excluding whole-chromosome-LOH chromosomes [1][2][3].

The **per-chromosome LOH fraction** is a different quantity from the HRD-LOH count and follows the fraction-LOH definition of the allele-specific copy-number tools:

`LOH_fraction(chr) = Σ length(segments with cn_minor == 0) / Σ length(all segments of chr)`

- homozygous deletions (0|0) are in the numerator, as in ASCAT `ascat.metrics` (`sum(size[nMinor==0])/sum(size)`) [4] and facets-suite `calculate_loh` (`sum(length[lcn==0])/sum(length[!is.na(lcn)])`) [5];
- the denominator is the covered (segmented) length, not the reference chromosome length [4][5].

The genome-wide autosomal value (ASCAT `LOH`, size `end − start + 1`, rounded to 4 decimals) is `ComputeAscatGenomeMetrics(...).LossOfHeterozygosity`.

scarHRD `calc.hrd` realises this as: `segLOH <- segSamp[segSamp[,nB] == 0 & segSamp[,nA] != 0,]`; `segLOH <- segLOH[segLOH[,4]-segLOH[,3] > sizelimit1,]` with `sizelimit1 = sizelimitLOH = 15e6`; `segLOH <- segLOH[!segLOH[,2] %in% chrDel,]`; `output[i] <- nrow(segLOH)` [2].

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | HRD-LOH score ≥ 0 | it is a count of regions (`nrow(segLOH) ≥ 0`) [2] |
| INV-02 | 0 ≤ LOH_fraction ≤ 1 per chromosome | LOH length is a subset of the covered length; overlapping segments are rejected |
| INV-03 | A counted LOH region has `cn_minor == 0` and `cn_major != 0` | LOH definition [2] |
| INV-04 | A counted LOH region has length strictly > 15,000,000 bp | size filter `> sizelimit1`, `sizelimitLOH = 15e6` [2] |
| INV-05 | No counted region lies on a whole-chromosome-LOH chromosome | `chrDel` exclusion [2]; Abkevich "< whole chromosome" [1] |
| INV-06 | The score is independent of input segment order | per-chromosome aggregation is set-based |

### 2.5 LOH classes and arm-level calls (PureCN `callLOH`)

With total copy number C = major + minor and minor-allele copy number M [6][7]:

| State | Rule |
|-------|------|
| Heterozygosity retained | M > 0 |
| Copy-neutral LOH | M = 0, C = 2 (PureCN "COPY-NEUTRAL LOH") |
| Hemizygous (copy-loss) LOH | M = 0, C = 1 |
| Amplified (copy-gain) LOH | M = 0, C ≥ 3 |
| Homozygous deletion | C = 0 (PureCN labels it "LOH"; reported separately here, `Ci ≠ 0` in [8]) |

PureCN names only "COPY-NEUTRAL LOH" and "LOH"; hemizygous / amplified split its "LOH" by C.

Arm calls (`R/callLOH.R` [6]): consecutive segments of equal (C, M) are merged; p = first position … centromere start,
q = centromere end … last position (an arm exists only when data reach it); each segment is clipped to each arm it
overlaps (closed intervals, size `end − start + 1`); `fraction.arm = round(size / arm size, 2)`; a row with M = 0 and
`fraction.arm > 0.9` (`arm.cutoff`) is "WHOLE ARM".

### 2.6 Percent genomic LOH (gLOH)

FoundationOne CDx definition [8][9] (the assay used by Swisher et al. 2017 [10]): over the 22 autosomes,

`gLOH = 100 × Σ length(non-excluded LOH) / Σ length(non-excluded regions of the genome)`

LOH is `Ci ≠ 0 and Mi = 0`. Excluded: (1) LOH segments spanning ≥ 90% of a whole chromosome or chromosome arm;
(2) regions where LOH inference is ambiguous (too few heterozygous SNPs). The labelled "LOH high" cut-off is ≥ 16 [8]
(ARIEL2 prespecified ≥ 14 [10]); the method returns the percentage only.

Conventions the sources do not fix (choices of this implementation):

- An LOH "segment" is a run of consecutive LOH segments of one chromosome (any copy number, across unassessed gaps, as
  scarHRD merges LOH states), so an arm loss split by segmentation is one event; a homozygous deletion or heterozygous
  segment ends the run. A run reaching the threshold on either arm or on the chromosome is excluded as a whole.
- Arm / chromosome extents are those covered by the input (as in PureCN), lengths are `end − start`.
- Ambiguous regions are expressed by leaving them out of the input.

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| segments | `IEnumerable<AlleleSpecificSegment>` | required | Allele-specific CN segments (chr, start, end, major CN, minor CN) | not null; each `End > Start`; copy numbers ≥ 0 (alleles accepted in either order); no overlap within a chromosome |
| includeHomozygousDeletions | `bool` | `true` (fraction only) | `false` restricts the numerator to `cn_minor == 0 && cn_major != 0` | |
| chromosome | `string` | required (fraction only) | Chromosome to score for `CalculateLOHFraction` | not null |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `LohResult.Regions` | `IReadOnlyList<LohRegion>` | The qualifying LOH regions (> 15 Mb, not whole-chromosome) |
| `LohResult.Score` | `int` | HRD-LOH score = number of qualifying regions |
| `CalculateHrdLohScore` | `int` | The HRD-LOH score directly |
| `CalculateLOHFraction` | `double` | Covered-length-weighted fraction (minor == 0) of one chromosome ∈ [0,1] |
| `ClassifyLohSegment` | `LohCopyState` | LOH class of one segment (§2.5) |
| `CallLoh` | `IReadOnlyList<LohSegmentCall>` | Arm-clipped rows (chromosome, start, end, arm, C, M, state, arm fraction, whole-arm), ordered 1…22, X; p before q |
| `CalculateGenomicLoh` | `GenomicLohResult` | gLOH percent (`null` = unknown, nothing assessable), LOH and assessed lengths, excluded events |

### 3.3 Preconditions and Validation

Coordinates are in base pairs; segment length = `End − Start` (per scarHRD `seg[,4]-seg[,3]`, no `+1`) [2]. Null `segments` (or null `chromosome`) → `ArgumentNullException`. A segment with `End ≤ Start` or a negative copy number → `ArgumentException`. Two segments of one chromosome that overlap (`next.Start < previous End`) → `ArgumentException`: they would double-count length and make the merge depend on input order. A shared boundary is not an overlap. `CalculateLOHFraction` for a chromosome absent from the input returns `0.0` (no covered length). Chromosome identifiers are matched with ordinal (case-sensitive) string comparison.

## 4. Algorithm

### 4.1 High-Level Steps

1. Validate each segment, order its alleles so that major ≥ minor (scarHRD `preprocess.hrd` swaps the two columns), and group by chromosome (first-seen order).
2. Reject overlapping segments. For the HRD-LOH score drop sex chromosomes (X / Y / 23 / 24, with or without `chr`), sort by start and merge consecutive segments with equal (major, minor) copy numbers [2].
3. Skip chromosomes where every segment has `cn_minor == 0` — whole-chromosome LOH.
4. Cap the major copy number at 1 and merge again (scarHRD `calc.hrd` + `shrink.seg.ai`), regardless of the gap between consecutive segments.
5. Keep LOH regions with length strictly > 15 Mb; the count is the HRD-LOH score.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

| Rule | Value | Source |
|------|-------|--------|
| LOH segment | `cn_minor == 0 && cn_major != 0` | scarHRD `calc.hrd` [2] |
| Min region length | `> 15,000,000 bp` (strict) | Abkevich 2012 [1]; scarHRD `sizelimitLOH=15e6` [2] |
| Whole-chromosome exclusion | all segments `cn_minor == 0` → excluded | scarHRD `chrDel` [2]; Abkevich [1] |
| Segment merge | consecutive segments of equal allele state (major capped at 1), any gap | scarHRD `shrink.seg.ai` [2] |
| Allele order | major ≥ minor (swap when B > A) | scarHRD `preprocess.hrd` [2] |
| Sex chromosomes | X / Y / 23 / 24 excluded from HRD-LOH | scarHRD `preprocess.hrd` [2] |

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `DetectLOH` | O(n log n) | O(n) | n = segment count; dominated by per-chromosome sort for merging |
| `CalculateLOHFraction` | O(n) | O(1) | single pass over segments |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [OncologyAnalyzer.HrdLoh.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.HrdLoh.cs)

- `OncologyAnalyzer.DetectLOH(IEnumerable<AlleleSpecificSegment>)`: returns the qualifying LOH regions and the HRD-LOH score.
- `OncologyAnalyzer.CalculateHrdLohScore(IEnumerable<AlleleSpecificSegment>)`: returns the HRD-LOH score directly.
- `OncologyAnalyzer.CalculateLOHFraction(IEnumerable<AlleleSpecificSegment>, string)`: per-chromosome length-weighted LOH fraction ∈ [0,1]; a three-argument overload takes `includeHomozygousDeletions`.
- `OncologyAnalyzer.ClassifyLohSegment(AlleleSpecificSegment)`, `OncologyAnalyzer.CallLoh(segments, genome, armCutoff)`: LOH classes and arm-level calls (§2.5).
- `OncologyAnalyzer.CalculateGenomicLoh(segments, genome)`: percent genomic LOH (§2.6).

`CallLoh` and `CalculateGenomicLoh` need the full segmentation (heterozygous segments included). Centromeres are the
UCSC cytoBand `acen` bounds of the class (autosomes), plus chrX for `CallLoh` only (GRCh38 58.1–63.8 Mb, GRCh37
58.1–63.0 Mb). chrX is reported as in PureCN; omit it for male samples. Other sequences are dropped. `CallLoh` matches
`callLOH.R` (R 4.3.3) row for row on 88,955 rows from random segmentations; `CalculateGenomicLoh` matches an
independent Python implementation of §2.6 on 8,972 samples.

### 5.2 Current Behavior

Detection operates on already-segmented allele-specific copy number (the scarHRD `seg`-table shape); upstream segmentation / B-allele-frequency modelling is out of scope (cf. ONCO-CNA-001). No substring/pattern search is involved, so the repository suffix tree is **not applicable** (the input is numeric segments, not sequence text). `CalculateLOHFraction` deliberately applies neither the 15 Mb size filter nor the whole-chromosome exclusion — it reports the raw per-chromosome LOH burden of ASCAT / facets-suite (§2.2), distinct from the HRD-LOH count. The default equals the facets-suite per-chromosome expression on 1500 random chromosome tables (R 4.3.3).

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- LOH segment condition `cn_minor == 0 && cn_major != 0` [2].
- Strict 15 Mb length filter (`> 15,000,000 bp`) [1][2].
- Whole-chromosome-LOH exclusion [1][2].
- Allele ordering, sex-chromosome exclusion and same-state merge of `preprocess.hrd` / `calc.hrd` [2]; identical HRD-LOH counts to scarHRD R on 600 random segment tables (ONCO-HRD-001 Evidence).

**Not implemented:**

- Computing allele-specific copy-number segments from raw reads / BAF / VCF — **users should rely on:** an upstream segmenter (e.g. ASCAT/Sequenza/FACETS) feeding `AlleleSpecificSegment`; tracked as ONCO-CNA-001.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Length exactly 15,000,000 bp | not counted | strict `>` filter [2] |
| Homozygous deletion (minor=0, major=0) | not counted in HRD-LOH; counted in the LOH fraction by default | scarHRD `cn_major != 0` [2]; ASCAT / facets-suite [4][5] |
| Heterozygous retained (minor≠0) | not counted | `cn_minor == 0` clause [2] |
| Whole-chromosome LOH | not counted | `chrDel` exclusion [1][2] |
| Empty input | score 0; fraction 0 | empty domain |
| Null input | `ArgumentNullException` | input validation |
| `End ≤ Start` or negative CN | `ArgumentException` | invalid segment |
| Overlapping segments on a chromosome | `ArgumentException` | a segmentation assigns one state per position |

### 6.2 Limitations

Requires allele-specific copy-number segments as input; tumour purity / ploidy correction and the BAF→copy-number inference are assumed already applied upstream. Whole-chromosome detection is segment-coverage based (all provided segments on the chromosome are LOH); incomplete chromosome coverage in the input could under-call the whole-chromosome condition.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
var segments = new[]
{
    new OncologyAnalyzer.AlleleSpecificSegment("1", 0, 20_000_000, 1, 0),       // 20 Mb LOH → counted
    new OncologyAnalyzer.AlleleSpecificSegment("1", 20_000_000, 60_000_000, 1, 1), // het, not LOH
    new OncologyAnalyzer.AlleleSpecificSegment("2", 0, 10_000_000, 2, 0),       // LOH but ≤ 15 Mb
};
int score = OncologyAnalyzer.CalculateHrdLohScore(segments); // 1
double frac = OncologyAnalyzer.CalculateLOHFraction(segments, "1"); // 20M / 60M = 0.3333...
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [OncologyAnalyzer_DetectLOH_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_DetectLOH_Tests.cs) — covers `INV-01`..`INV-06`
- Evidence: [ONCO-LOH-001-Evidence.md](../../../docs/Evidence/ONCO-LOH-001-Evidence.md)
- Related algorithms: [HRD composite score](../Oncology/HRD_Score.md)

## 8. References

1. Abkevich V, Timms KM, Hennessy BT, et al. 2012. Patterns of genomic loss of heterozygosity predict homologous recombination repair defects in epithelial ovarian cancer. Br J Cancer 107(10):1776–1782. https://doi.org/10.1038/bjc.2012.451 (PMID 23047548)
2. Sztupinszki Z, et al. scarHRD R package — `calc.hrd` / `scar_score`. https://github.com/sztup/scarHRD/blob/master/R/calc.hrd.R
3. Christinat Y. oncoscanR `score_loh` documentation. https://rdrr.io/github/yannchristinat/oncoscanR/man/score_loh.html
4. ASCAT `R/ascat.metrics.R`. https://github.com/VanLoo-lab/ascat/blob/master/ASCAT/R/ascat.metrics.R
5. facets-suite `R/copy-number-scores.R` (`calculate_loh`). https://github.com/mskcc/facets-suite/blob/master/R/copy-number-scores.R
6. Riester M, et al. PureCN `R/callLOH.R`. https://github.com/lima1/PureCN/blob/master/R/callLOH.R
7. Ryland GL, et al. 2015. Loss of heterozygosity: what is it good for? BMC Med Genomics 8:45 (copy-loss vs copy-neutral LOH). https://doi.org/10.1186/s12920-015-0123-z
8. FDA PMA P160018/S001, Summary of Safety and Effectiveness Data. https://www.accessdata.fda.gov/cdrh_docs/pdf16/P160018S001b.pdf
9. FoundationOne CDx Technical Information (P170019/S043). https://www.accessdata.fda.gov/cdrh_docs/pdf17/P170019S043C.pdf
10. Swisher EM, et al. 2017. Rucaparib in relapsed, platinum-sensitive high-grade ovarian carcinoma (ARIEL2 Part 1). Lancet Oncol 18(1):75–87. https://doi.org/10.1016/S1470-2045(16)30559-9
