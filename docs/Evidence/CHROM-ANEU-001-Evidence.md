# CHROM-ANEU-001: Aneuploidy Detection - Evidence Document

**Test Unit ID:** CHROM-ANEU-001  
**Algorithm Group:** Chromosome Analysis  
**Date:** 2026-02-01  
**Status:** Complete

---

## 1. Authoritative Sources

### 1.1 Primary Sources

| Source | Type | URL/Reference |
|--------|------|---------------|
| Wikipedia (Aneuploidy) | Encyclopedia | https://en.wikipedia.org/wiki/Aneuploidy |
| Wikipedia (Copy Number Variation) | Encyclopedia | https://en.wikipedia.org/wiki/Copy_number_variation |
| Griffiths et al. (2000) | Textbook | "An Introduction to Genetic Analysis" 7th ed., W.H. Freeman |
| Santaguida & Amon (2015) | Review | doi:10.1038/nrm4025 |
| McCarroll & Altshuler (2007) | Review | doi:10.1038/ng2080 |

### 1.2 Key Definitions from Sources

**Aneuploidy** (Wikipedia):
> "The presence of an abnormal number of chromosomes in a cell, for example a human somatic cell having 45 or 47 chromosomes instead of the usual 46."

**Copy Number Terminology** (Wikipedia):
- **Nullisomy**: 0 copies (lethal for autosomes)
- **Monosomy**: 1 copy (e.g., Turner syndrome 45,X)
- **Disomy**: 2 copies (normal diploid state)
- **Trisomy**: 3 copies (e.g., Down syndrome, chr21)
- **Tetrasomy**: 4 copies
- **Pentasomy**: 5 copies

---

## 2. Algorithm Behavior

### 2.1 Copy Number Detection from Read Depth

The implementation uses depth ratio for copy number estimation:

```
logRatio = log2(observedDepth / medianDepth)
copyNumber = round(2^logRatio × 2)
```

**Depth to Copy Number Mapping:**
| Depth Ratio | Log2 Ratio | Estimated CN |
|-------------|------------|--------------|
| 0.0 | -∞ | 0 (Nullisomy) |
| 0.5 | -1.0 | 1 (Monosomy) |
| 1.0 | 0.0 | 2 (Disomy/Normal) |
| 1.5 | 0.58 | 3 (Trisomy) |
| 2.0 | 1.0 | 4 (Tetrasomy) |

### 2.2 Whole Chromosome Aneuploidy Classification

Classification requires dominant copy number across chromosome (default ≥80% of bins):
- CN=0 → Nullisomy
- CN=1 → Monosomy
- CN=2 → Normal (no aneuploidy)
- CN=3 → Trisomy
- CN=4 → Tetrasomy
- CN=5 → Pentasomy
- CN>5 → "Polysomy (N copies)" (polysomy = more than the normal two copies; same term table as CHROM-KARYO-001)

---

## 3. Test Cases from Sources

### 3.1 Documented Clinical Examples

| Condition | Chromosome | Copy Number | Source |
|-----------|------------|-------------|--------|
| Down syndrome | chr21 | 3 (Trisomy) | Wikipedia |
| Edwards syndrome | chr18 | 3 (Trisomy) | Wikipedia |
| Patau syndrome | chr13 | 3 (Trisomy) | Wikipedia |
| Turner syndrome | chrX | 1 (Monosomy) | Wikipedia |
| Klinefelter syndrome | chrX | 3 (XXY) | Wikipedia |

### 3.2 Detection Thresholds

From implementation analysis:
- Copy number capped at `maxCopyNumber` (default 10; repository choice, CNVkit has no cap)
- Confidence = 1 - min(1, |implied - observed|)
  - where implied = (p·copyNumber + (1−p)·x)/ploidy (= copyNumber/2 by default), observed = 2^logRatio
- minFraction = 0.8: arm-level cutoff of Taylor et al. 2018 (see §9)

---

## 4. Edge Cases

### 4.1 From Sources

1. **Mosaicism**: Variable copy number across cells (Wikipedia)
   - Implementation: Handled by minFraction parameter
   
2. **Sex chromosomes**: Different baseline (Wikipedia)
   - Males: 1 copy of X, 1 copy of Y
   - Implementation: `expectedCopyNumbers` states the normal copies per chromosome (default: 2 everywhere)

### 4.2 Implementation-Specific

1. **Empty input**: Returns empty enumerable
2. **Zero or negative median depth**: Returns empty (prevents division by zero)
3. **Multiple chromosomes**: Groups by chromosome name
4. **Binning**: Aggregates depth values by position/binSize

---

## 5. Invariants

### 5.1 DetectAneuploidy

| Invariant | Source |
|-----------|--------|
| CopyNumber ∈ [0, maxCopyNumber] | Implementation (capped) |
| Confidence ∈ [0, 1] | Implementation |
| LogRatio = log2(depth/medianDepth) | Mathematical definition |
| Output bins are ordered | Implementation (OrderBy) |

### 5.2 IdentifyWholeChromosomeAneuploidy

| Invariant | Source |
|-----------|--------|
| Only returns chromosomes whose CN differs from the expected one (default 2) | Definition of aneuploidy |
| Requires minFraction of consistent CN | Implementation |
| Type names match standard terminology | Wikipedia |

### 5.3 Confidence at Exact Boundaries

| Depth Ratio | CN | Expected | Observed | Confidence |
|-------------|-----|----------|----------|------------|
| 0.0 | 0 | 0.0 | 0.0 | 1.0 |
| 0.5 | 1 | 0.5 | 0.5 | 1.0 |
| 1.0 | 2 | 1.0 | 1.0 | 1.0 |
| 1.5 | 3 | 1.5 | 1.5 | 1.0 |
| 2.0 | 4 | 2.0 | 2.0 | 1.0 |

All exact CN boundary ratios yield confidence = 1.0 (verified in S1 test).

---

## 6. Fallback Strategy

Not applicable - sufficient authoritative sources found.

---

## 7. Documented Limitations

1. **Sex chromosome handling**: the caller states the normal copies of X/Y (`expectedCopyNumbers`).
   - For males, a single X is normal; without the parameter it is reported as a monosomy.

2. **Partial aneuploidy**: Wikipedia mentions partial monosomy/trisomy from translocations.
   - Implementation detects regional CN changes at bin level.
   - Whole chromosome classification requires consistent CN across ≥80% of bins.

---

## 8. References

1. Wikipedia contributors. "Aneuploidy." Wikipedia, The Free Encyclopedia. 25 Nov 2025.
2. Wikipedia contributors. "Copy number variation." Wikipedia, The Free Encyclopedia. 12 Dec 2025.
3. Griffiths AJF, et al. An Introduction to Genetic Analysis. 7th ed. New York: W.H. Freeman; 2000.
4. Santaguida S, Amon A. Short- and long-term effects of chromosome mis-segregation and aneuploidy. Nat Rev Mol Cell Biol. 2015;16(8):473-485.
5. McCarroll SA, Altshuler DM. Copy-number variation and association studies of human disease. Nat Genet. 2007;39(7 Suppl):S37-42.
6. Talevich E, et al. CNVkit: genome-wide copy number detection and visualization from targeted DNA sequencing. PLoS Comput Biol. 2016;12:e1004873.
7. Taylor AM, et al. Genomic and functional approaches to understanding cancer aneuploidy. Cancer Cell. 2018;33:676-689. doi:10.1016/j.ccell.2018.03.007

---

## 9. Re-validation 2026-12-22 (review batch B19)

**CNVkit** `cnvlib/call.py` (raw.githubusercontent.com/etal/cnvkit/master, read; PyPI 0.9.14, run):

- `_log2_ratio_to_absolute_pure`: `ncopies = ref_copies * 2**log2_ratio`.
- `_log2_ratio_to_absolute`: `(ref_copies * 2**log2_ratio - normal_copies * (1 - purity)) / purity`, then `max(0, …)`.
- `do_call`: `outarr["cn"] = absolutes.round().astype("int")` (half to even).
- `get_as_dframe_and_set_reference_and_expect_copies`: expected copies of chrX are `ploidy // 2` in a male, of chrY `ploidy // 2` in a male and 0 in a female.

Output of `tools/review/oracles/B19/aneu_cnvkit_oracle.py` (baseline depth 30):

| Setting | Depth → CN |
|---|---|
| pure, ploidy 2 | 0→0, 0.3→0, 7.4→0, 7.5→0, 7.6→1, 22.5→2, 37.5→2, 37.6→3, 52.5→4, 67.5→4, 105→7, 150→10, 300→20 |
| pure, ploidy 3 | 10→1, 20→2, 30→3, 40→4, 50→5 |
| purity 0.3, male | autosomes 30→2, 33→3, 27→1, 36→3, 10→0; chrX 15→1, 19.5→2; chrY 15→1, 10.5→0 |

CNVkit always treats chrY as haploid in its reference (log2 0 = one copy). The baseline here is one depth for all chromosomes, so the script adds 1 to the chrY log2 ratio.

**Taylor et al. 2018**: seen only as a search extract (the publisher and eScholarship PDFs returned HTTP 403). An arm is altered when the event covers more than 80 % of it (≥ 0.8 in the supplementary table note) and unaltered at 20 % or less; values between are not called.

**Polysomy**: search extracts (encyclopedia entry, ScienceDirect topic page) define it as extra copies of one or more chromosomes; trisomy, tetrasomy and pentasomy are its named cases.

---

## 10. GC correction 2026-12-23 (review batch B19, item A34)

- Ginkgo `scripts/process.R` (raw.githubusercontent.com/robertaboukhalil/ginkgo, read): `lowess.gc = function(jtkx, jtky) { jtklow = lowess(jtkx, log(jtky), f=0.05); jtkz = approx(jtklow$x, jtklow$y, jtkx); return(exp(log(jtky) - jtkz$y)) }`. The function comes from Baslan et al. 2012 (doi:10.1038/nprot.2012.039; bibliographic record checked, article not opened).
- Difference from Ginkgo: it adds 1 to every count so that empty bins can be fitted. Here empty bins are left out of the fit and stay 0. The result is multiplied by the median depth of the fitted bins, so `medianDepth` keeps its scale.

`tools/review/oracles/B19/aneu_gc_oracle.R` (R `lowess`, `delta = 0`): 300 bins, chr1 2 copies, chr2 3, chr3 1, depth multiplied by exp(−30·(GC − 0.43)²).

| Bin | GC | Depth | log2, span 0.3 | log2, span 0.05 |
|---|---|---|---|---|
| 0 (2 copies) | 0.350 | 24.759 | −0.131993693504 | −0.112452673593 |
| 200 (3 copies) | 0.404 | 45.244 | 0.560134013665 | 0.569800661740 |
| 299 (1 copy) | 0.458 | 14.302 | −1.137117597154 | −1.146531647029 |

Bins with the true copy number: 260 of 300 without correction, 299 with it (the remaining bin has depth 0 by construction). The library agrees with R within 1e-9.
