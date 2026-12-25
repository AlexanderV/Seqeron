# Microsatellite Instability (MSI) Detection

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology |
| Test Unit ID | ONCO-MSI-001 |
| Related Projects | Seqeron.Genomics.Oncology |
| Implementation Status | Implemented |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Microsatellite instability (MSI) is a hypermutable phenotype caused by defective DNA mismatch repair, used clinically to predict response to immune-checkpoint blockade and to screen for Lynch syndrome. This unit implements (a) the paired tumor-normal MSIsensor per-locus test from repeat-length histograms, FDR correction and MSI score [1][4] and MSIsensor's tumor-only entropy mode on the same histograms [4], (b) scoring and classification from already-called per-locus flags with the MSIsensor2 20% cutoff [2], and (c) the NCI/Bethesda marker-count / marker-fraction classification [3][5]. Read alignment and repeat-length counting from BAM files are not part of the library.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Microsatellites are short tandem repeats (e.g. mononucleotide runs such as BAT-25, BAT-26) whose length is destabilised when mismatch repair fails. MSIsensor-family tools build expected (normal) and observed (tumor) repeat-length distributions per locus, test each locus, and summarise the sample by the fraction of loci that are unstable [1]. The classic clinical assay (NCI/Bethesda) scores instability across a validated 5-marker panel [3].

### 2.2 Core Model

**Continuous MSI score.** For a sample with `u` unstable loci among `n` valid evaluated loci [1][2]:

```
MSI score = u / n          (reported as a fraction in [0,1]; ×100 for percent)
```

**Paired per-locus test (MSIsensor [1][4]).** For each locus, `N[i]` and `T[i]` are the numbers of normal and tumor reads with `i+1` repeat units. The locus is evaluated only if both totals are at least the coverage cutoff (20; WGS 15). The 2×k table of the k non-empty bins gives Pearson's `X² = Σ (O−E)²/E`, `df = k−1`, `p = Q(df/2, X²/2)` (p = 1 if k = 1 or X² = 0). Over the m evaluated loci sorted by p, `FDR = p·m/rank`; a locus is somatic (unstable) if its own FDR ≤ 0.05 (MSIsensor does not apply the BH step-up monotonisation; BH is available as an option). Score = unstable / evaluated.

**Tumor-only per-locus rule (MSIsensor entropy mode [4]).** `msisensor msi` given `-t` without `-n` runs `HomoSite::DisTumorSomatic`. A locus is evaluated if the tumor total (all bins) is at least the coverage cutoff (20). Bins with fewer than 3 reads are set to 0; with `p_i` the frequencies of the k remaining bins,

```
value = ( −Σ p_i ln p_i ) / k        (0 if k = 0)
unstable iff value ≥ 0.3             (param.cpp comentropyThreshold, -i)
```

No statistical test or FDR correction is applied; score = unstable / evaluated. Because `value ≤ ln(k)/k`, at 0.3 only loci with k = 2–5 retained bins can be called (ln 6/6 = 0.2986, and ln k/k keeps falling): a locus spread over six or more bins is reported stable. This is the behaviour of the source and is reproduced as is.

**Continuous classification.** MSIsensor2 [2]: a sample is **MSI-High** when `MSI score ≥ 20%` (inclusive); otherwise stable.

**Categorical (Bethesda) classification.** On the 5-marker reference panel [3]: **MSI-H** if ≥ 2 markers are unstable, **MSI-L** if 1, **MSS** if 0. With more than 5 markers the criteria are fractional: **MSI-H** if at least 30–40% of markers are unstable, **MSI-L** if some but fewer [5][6]. The default fraction is 30% [6]; 40% is reported by Umar et al. 2004 [5] and can be passed.

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | 0 ≤ MSI score ≤ 1 | score = u/n with 0 ≤ u ≤ n [1][2] |
| INV-02 | score = u/n exactly | direct definition [2] |
| INV-03 | continuous status = MSI-High iff score ≥ 0.20 | MSIsensor2 cutoff [2] |
| INV-04 | Bethesda, ≤5 markers: 0→MSS, 1→MSI-L, ≥2→MSI-H; >5 markers: MSI-H iff u/n ≥ 0.30 (default), else MSI-L (u>0) / MSS | [3][5][6] |
| INV-05 | Paired and tumor-only paths: score = unstable / evaluated (coverage-passing) loci | [1][4] |
| INV-06 | Tumor-only: 0 ≤ entropy value ≤ ln(k)/k for k retained bins | entropy ≤ ln k [4] |

### 2.5 Comparison with Related Methods

| Aspect | Computational (MSIsensor2) | Clinical (Bethesda panel) |
|--------|---------------------------|---------------------------|
| Input | fraction of unstable loci (NGS, many loci) | discrete count over 5 validated markers |
| MSI-H rule | score ≥ 20% [2] | ≥ 2/5 markers unstable [3] |
| MSI-L band | not defined on the continuous score | exactly 1/5 marker [3] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| unstableLoci | int | required | unstable loci count | 0 ≤ unstableLoci ≤ totalLoci |
| totalLoci | int | required | valid evaluated loci | > 0 |
| score | double | required | MSI score (fraction) | finite, in [0,1] |
| unstableMarkers / totalMarkers | int | required | Bethesda marker counts | 0 ≤ unstable ≤ total; total > 0 |
| locusUnstableFlags | IEnumerable&lt;bool&gt; | required | per-locus stability (true=unstable) | non-null, non-empty |
| largePanelMsiHighFraction | double | 0.30 | MSI-H fraction for panels > 5 markers | (0,1] |
| loci | IEnumerable&lt;MsiLocusHistogram&gt; | required | normal/tumor read counts by repeat count (element i = i+1 units) | counts ≥ 0; ≥ 1 evaluable locus |
| options | MsiSensorOptions | MinimumCoverage 20, NormalizeCoverage false, FdrThreshold 0.05, FdrMethod MsiSensor, MsiHighScoreThreshold 0.035 | parameters of the paired test (tumor-only uses MinimumCoverage and the two rows below) | ranges validated |
| options.ComentropyThreshold | double | 0.3 | tumor-only entropy cut-off (`-i`), inclusive | ≥ 0 |
| options.TumorOnlyMsiHighScoreThreshold | double? | null | tumor-only MSI-H score cut-off; null = no status | [0,1] |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| (CalculateMSIScore) | double | MSI score in [0,1] |
| (ClassifyMSIStatus / ClassifyBethesdaPanel) | MsiStatus | MSS / MSI_Low / MSI_High |
| MsiResult | record struct | UnstableLoci, TotalLoci, Score, Status |
| MsiSensorResult | record | Summary (MsiResult) and per-locus coverage, difference, X², df, p, FDR, IsUnstable |
| MsiTumorOnlyResult | record | UnstableLoci, TotalLoci, Score, Status (null unless a cut-off is given), per-locus coverage, retained bins, entropy value, IsUnstable |

### 3.3 Preconditions and Validation

`CalculateMSIScore` throws `ArgumentOutOfRangeException` if `totalLoci ≤ 0`, `unstableLoci < 0`, or `unstableLoci > totalLoci`. `ClassifyMSIStatus` throws if `score` is non-finite or outside [0,1]. `ClassifyBethesdaPanel` throws if `totalMarkers ≤ 0`, `unstableMarkers < 0`, or `unstableMarkers > totalMarkers`. `DetectMSI` throws `ArgumentNullException` on null and `ArgumentOutOfRangeException` on an empty sequence (no valid loci). The 20% continuous cutoff is inclusive.

## 4. Algorithm

### 4.1 High-Level Steps

1. Count unstable loci `u` and valid loci `n` (or accept them directly).
2. Compute MSI score = `u / n` [1][2].
3. Continuous classification: MSI-High iff score ≥ 0.20 [2].
4. Categorical classification (Bethesda): ≥2→MSI-H, 1→MSI-L, 0→MSS [3].

### 4.2 Decision Rules, Scoring, Reference Tables

| Constant | Value | Source |
|----------|-------|--------|
| MsiHighScoreThreshold | 0.20 (≥, inclusive) | niu-lab/msisensor2 README [2] |
| BethesdaMsiHighMarkerCount | 2 | Boland et al. 1998 [3] |
| BethesdaMsiLowMarkerCount | 1 | Boland et al. 1998 [3] |
| BethesdaLargePanelMsiHighFraction | 0.30 | [6]; 40% in [5] |
| MsiSensorPairedScoreThreshold | 0.035 (≥) | Niu et al. 2014 [1]: MSI > 3.5, MSS < 3.5 |
| MsiSensorComentropyThreshold | 0.3 (≥) | MSIsensor `param.cpp` [4] |
| MsiSensorTumorOnlyMinimumBinReads | 3 | MSIsensor `homo.cpp` `Comentropy` [4] |

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| CalculateMSIScore / Classify* | O(1) | O(1) | arithmetic / comparison |
| DetectMSI | O(n) | O(1) | single pass over n loci flags |
| DetectMSIFromLengthDistributions | O(n·b + n log n) | O(n·b) | n loci, b length bins; sort for FDR |
| DetectMSITumorOnly | O(n·b) | O(n·b) | n loci, b length bins |

This is not a search/matching unit, so the repository suffix tree is **not applicable** (no substring search, pattern matching, or occurrence enumeration is performed).

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [OncologyAnalyzer.TmbMsi.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.TmbMsi.cs)

- `OncologyAnalyzer.CalculateMSIScore(int, int)`: fraction unstable/total.
- `OncologyAnalyzer.ClassifyMSIStatus(double)`: continuous MSI-H (≥20%) vs MSS.
- `OncologyAnalyzer.ClassifyBethesdaPanel(int, int, double)`: categorical MSS/MSI-L/MSI-H.
- `OncologyAnalyzer.DetectMSIFromLengthDistributions(loci, options)`: paired MSIsensor test.
- `OncologyAnalyzer.DetectMSITumorOnly(loci, options)`: MSIsensor tumor-only entropy mode (tumor histograms only).
- `OncologyAnalyzer.DetectMSI(IEnumerable<bool>)`: end-to-end count → score → status.

### 5.2 Current Behavior

The continuous `ClassifyMSIStatus` returns only MSI_High or MSS (no MSI_Low band), because MSIsensor2 defines only a binary MSI-H cutoff on the continuous score [2]; MSI_Low is produced solely by `ClassifyBethesdaPanel` from a discrete marker count [3]. `DetectMSI` uses the MSIsensor2 continuous cutoff; the paired path uses the paired cutoff 3.5% (MSIsensor itself reports only the score; other cohorts use e.g. ≥10%, set `MsiHighScoreThreshold`). The chi-square tail is computed with `StatisticsHelper.RegularizedGammaQ`, BH with `StatisticsHelper.BenjaminiHochbergAdjust`. No suffix tree is used (Section 4.3).

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- MSI score = unstable loci / valid loci [1][2].
- Continuous MSI-H at score ≥ 20% (inclusive) [2].
- Bethesda categorical: count rule for ≤5 markers, fraction rule for larger panels [3][5][6].
- MSIsensor paired test: coverage filter, Pearson chi-square, optional coverage normalization with integer truncation (`-z 1`), FDR rule, distribution-difference value, score [1][4].
- MSIsensor tumor-only mode: coverage filter, 3-read bin floor, mean-normalised entropy, 0.3 cut-off, score [4]. Compiled `DisTumorSomatic`/`Comentropy` and the library agree bit for bit on 20012 histograms (14904 evaluable, 7832 unstable).

**Deviation from the MSIsensor binary:**

- MSIsensor integrates the chi-square tail approximately (200-term series, approximate Γ, floor 1e-14). It returns 1e-14 (significant) for near-zero statistics with many bins, e.g. df 9, X² = 0.0100 (exact p = 0.999999999999). The library uses the exact tail. On 2694 simulated evaluable loci both gave identical calls; differences and X² agree with the compiled source and SciPy.

**Intentionally simplified:**

- No MSI_Low band on the continuous score: **consequence:** sub-cutoff samples report MSS.

**Not implemented:**

- Extraction of repeat-length histograms from BAM/reference (MSIsensor `scan` and read counting); **users should rely on:** MSIsensor's `_dis` output or an equivalent counter.
- MSIsensor2 (trained per-site models) tumor-only calling; **users should rely on:** MSIsensor2 to produce per-locus flags.
- MSIsensor-pro (multinomial slippage model, baseline-calibrated site selection): the separate proposed unit ONCO-MSIPRO-001, not part of this unit.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Continuous score has no MSI-L band | Assumption | sub-threshold samples → MSS | accepted | MSIsensor2 defines only binary MSI-H [2]; MSI-L via Bethesda count [3] |
| 2 | Tumor-only result has no status unless a cut-off is supplied | Source behaviour | caller chooses the cut-off | accepted | MSIsensor reports only the score; no tumor-only cut-off was found in its source or README |
| 3 | No evaluable locus throws (MSIsensor prints 0.00) | Deviation | same as the paired path | accepted | score undefined |

### 5.5 MANTIS (Kautto et al. 2017)

`DetectMSIMantis(loci, options)` takes the same repeat-length histograms as `DetectMSIFromLengthDistributions` and follows OSU-SRLab/MANTIS (`kmer_count_filter.py`, `calculate_instability.py`, `mantis.py` defaults). Per locus: repeat counts outside [floor(mu - s*sigma), ceil(mu + s*sigma)] of the sample's read distribution (population sigma, s = 3, normal and tumor separately) are dropped; a repeat count with fewer than 3 reads in both samples is dropped; the locus is dropped unless both samples keep at least 30 reads. The kept counts become fractions n_k, t_k, and the locus gets DIF = sum |t_k - n_k| (step-wise difference), EUC = sqrt(sum (t_k - n_k)^2) and COS = 1 - n.t / (|n||t|). The sample values are the means over loci and the sample is unstable when a mean is at least its threshold: DIF 0.4 (the authors' recommended metric, giving `Status`), EUC 0.187, COS 0.07. If no locus passes the filters the metrics are undefined and the method throws. Verification: the two Python scripts on 100 random locus sets (18 locked in tests), metrics equal to 1e-12. Read extraction from BAM files is the caller's. The `kmer_count_filter.py` command-line defaults (30/5 -> 20/5) differ from `mantis.py`; the latter, which is what a MANTIS run uses, is followed.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| 0 valid loci | throws | score u/n undefined [2] |
| unstable > valid | throws | 0 ≤ u ≤ n [2] |
| score = 0.20 | MSI-H | inclusive cutoff [2] |
| score = 0.0 | MSS | < 20% [2] |
| 1 of 5 markers | MSI-L | Boland 1998 [3] |
| 2 of 20 markers | MSI-L | fraction rule [6] |
| locus below coverage | not evaluated, excluded from denominator | [4] |
| one non-empty bin | paired p = 1; tumor-only value 0 (stable) | [4] |
| tumor-only: all bins < 3 reads, coverage ≥ 20 | evaluated, stable | [4] |
| empty flags / null | throws | no valid loci / guard |

### 6.2 Limitations

MSS vs MSI-L is unreliable on small panels [3]. The unit works from repeat-length histograms or per-locus calls, not from raw reads. Score cut-offs are cohort- and assay-specific and can be set in the paired and tumor-only paths. The tumor-only rule uses no normal or baseline, so germline heterozygosity can raise the entropy of a locus; site selection (MSIsensor analyses homopolymers of 10–50 and microsatellites of 5–40 units) is the caller's.

## 7. Examples and Related Material

### 7.1 Worked Example

```csharp
// 6 unstable of 20 valid loci → score 0.30 ≥ 0.20 → MSI-High (MSIsensor2).
var r = OncologyAnalyzer.DetectMSI(new[] {
    true,true,true,true,true,true,                 // 6 unstable
    false,false,false,false,false,false,false,
    false,false,false,false,false,false,false });  // 14 stable
// r.Score == 0.30, r.Status == MsiStatus.MSI_High

// Bethesda: 2 of 5 markers unstable → MSI-H.
var s = OncologyAnalyzer.ClassifyBethesdaPanel(2, 5); // MsiStatus.MSI_High
```

### 7.2 Applications and Use Cases

- **Immunotherapy selection:** MSI-H solid tumors are eligible for checkpoint-inhibitor therapy.
- **Lynch syndrome screening:** the Bethesda panel identifies tumors warranting germline MMR testing [3].

### 7.3 Related Tests, Evidence, or Documents

- Tests: [OncologyAnalyzer_DetectMSI_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_DetectMSI_Tests.cs) — covers `INV-01`–`INV-06`
- Evidence: [ONCO-MSI-001-Evidence.md](../../../docs/Evidence/ONCO-MSI-001-Evidence.md)

## 8. References

1. Niu B, Ye K, Zhang Q, Lu C, Xie M, McLellan MD, Wendl MC, Ding L. 2014. MSIsensor: microsatellite instability detection using paired tumor-normal sequence data. Bioinformatics 30(7):1015–1016. https://doi.org/10.1093/bioinformatics/btt755
2. niu-lab. msisensor2 — Microsatellite instability (MSI) detection for tumor only data. README (accessed 2026-06-14). https://github.com/niu-lab/msisensor2
3. Boland CR, Thibodeau SN, Hamilton SR, Sidransky D, Eshleman JR, Burt RW, et al. 1998. A National Cancer Institute Workshop on Microsatellite Instability for cancer detection and familial predisposition: development of international criteria for the determination of microsatellite instability in colorectal cancer. Cancer Res 58(22):5248–5257. https://pubmed.ncbi.nlm.nih.gov/9823339/
4. niu-lab/msisensor (ding-lab/msisensor), source `homo.cpp`, `chi.cpp`, `sample.cpp`, `param.cpp`, `window.cpp`. https://github.com/niu-lab/msisensor
5. Umar A, Boland CR, Terdiman JP, et al. 2004. Revised Bethesda Guidelines for HNPCC (Lynch syndrome) and microsatellite instability. J Natl Cancer Inst 96(4):261-268. https://pmc.ncbi.nlm.nih.gov/articles/PMC2933058
6. Br J Cancer article sj.bjc.6602534 (NCI 1998 rule: MSI-H at 30% or more of tested loci). https://www.nature.com/articles/6602534
7. Kautto EA, Bonneville R, Miya J, Yu L, Krook MA, Reeser JW, Roychowdhury S. 2017. Performance evaluation for rapid detection of pan-cancer microsatellite instability with MANTIS. Oncotarget 8(5):7452-7463. https://doi.org/10.18632/oncotarget.13918; source https://github.com/OSU-SRLab/MANTIS (raw.githubusercontent.com: mantis.py, kmer_count_filter.py, calculate_instability.py, helpers.py).
