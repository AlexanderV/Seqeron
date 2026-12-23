# Integrated Haplotype Score (iHS) — Selection Signature Detection

| Field | Value |
|-------|-------|
| Algorithm Group | Population Genetics |
| Test Unit ID | POP-SELECT-001 |
| Related Projects | Seqeron.Genomics.Population |
| Implementation Status | Complete (iHS pipeline; see §5.3 for what is not offered) |
| Last Reviewed | 2026-12-23 (B16 review) |

## 1. Overview

The integrated Haplotype Score (iHS) detects recent positive selection from phased haplotype
data by contrasting the rate of haplotype-homozygosity decay around the ancestral versus the
derived allele of a focal SNP [1]. A site under a recent selective sweep carries an unusually
long, conserved haplotype around the favored allele; iHS quantifies that asymmetry. The
computation is deterministic and exact for the formal definition: it builds the Extended
Haplotype Homozygosity (EHH) decay curves [2], integrates each into iHH by the trapezoidal rule,
and reports the unstandardized score ln(iHH_A/iHH_D) [1]. A separate frequency-binned
standardization converts these into approximately standard-normal, cross-comparable scores [1],
and a genome-wide scan summarizes windows by the proportion of SNPs with |iHS| > 2 [1].

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Under a recent positive sweep, the selected allele rises in frequency faster than recombination
can break down the haplotype it sits on, so haplotype homozygosity extends further than expected
under neutrality [1][2]. Comparing the favored (typically derived) allele against the alternative
(typically ancestral) allele controls for local recombination rate and demography, because both
alleles share the same genomic background [1].

### 2.2 Core Model

**Extended Haplotype Homozygosity (EHH).** For chromosomes carrying a core allele *c*, extended
to marker *x_i*, EHH is the probability that two randomly chosen core-carrying chromosomes are
identical over the interval [2][3]:

EHH_c(x_i) = Σ_{h ∈ H_c(x_i)} C(n_h, 2) / C(n_c, 2)

where n_h is the count of each distinct extended haplotype *h* and n_c the number of
core-carrying chromosomes; C(n,2) = n(n−1)/2 [3]. The rehh form
EHH = (1/(n_a(n_a−1))) Σ_k n_k(n_k−1) is algebraically identical [4].

**Integrated EHH (iHH).** iHH is the area under the EHH curve, joined by straight lines
(trapezoidal rule) against marker positions, summed in both directions away from the core SNP,
truncated at the first marker where EHH reaches the 0.05 cutoff (that marker's trapezoid is included; scikit-allel `ehh_cur <= min_ehh`, selscan `while ehh > cutoff`, rehh `y <= limehh`) [1][3][4]:

iHH_c = Σ_i ½(EHH_c(x_{i−1}) + EHH_c(x_i))·g(x_{i−1}, x_i)

over downstream and upstream markers, where g is the distance between adjacent markers [3]. Voight's
bookkeeping rules [1] (M&M): if the region with EHH > 0.05 reaches a chromosome end or the start of a
gap > 200 kb, **no iHS is reported**; a gap of 20-200 kb has its genetic length multiplied by 20/g
(g in kb). iHS is computed only for SNPs with minor allele frequency > 5%.

**Unstandardized iHS** [1]:

unstandardized iHS = ln(iHH_A / iHH_D)

(ancestral numerator, derived denominator). selscan and scikit-allel `ihs` adopt the reciprocal
ln(iHH_1/iHH_0) = ln(iHH_D/iHH_A) (selscan explicitly notes the sign difference from Voight [3]); rehh uses Voight's ln(IHH_A/IHH_D). The overload that integrates precomputed EHH curves (§5.2) keeps the selscan / scikit-allel sign.

**Standardized iHS** [1]:

iHS = (ln(iHH_A/iHH_D) − E_p[ln(iHH_A/iHH_D)]) / SD_p[ln(iHH_A/iHH_D)]

where the expectation and standard deviation are taken over SNPs whose derived allele frequency
*p* falls in the same bin; the result is approximately standard normal [1].

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Haplotypes are correctly phased and ancestral state is known | Mis-phasing or mis-polarization flips/biases the iHS sign and magnitude [1] |
| ASM-02 | Standardization bins contain enough SNPs at each derived-allele frequency | Sparse bins give unstable E/SD estimates and noisy standardized scores [1] |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | EHH ∈ [0,1]; EHH = 1 for a single chromosome, 0 for all-distinct haplotypes (the iHH of an allele carried by one chromosome is undefined: NaN) | ratio of pair counts C(n_h,2)/C(n_c,2) [3] |
| INV-02 | iHH ≥ 0 | sum of non-negative trapezoid areas [1][3] |
| INV-03 | Balanced EHH decay ⇒ unstandardized iHS = 0 | iHH_A/iHH_D ≈ 1 ⇒ ln(1) = 0 [1] |
| INV-04 | ln(iHH_A/iHH_D) = −ln(iHH_D/iHH_A) | logarithm of reciprocal; matches Voight vs selscan sign note [1][3] |
| INV-05 | Standardized scores within a bin have mean 0 (sd 1 when >1 element); undefined (NaN) for a lone or constant bin | subtract bin mean, divide by bin sd [1] |
| INV-06 | Scan ProportionExtreme = ExtremeCount / SnpCount ∈ [0,1] | count of |iHS|>2 over window size [1] |

### 2.5 Comparison with Related Methods

| Aspect | iHS | Tajima's D / Fay & Wu's H |
|--------|-----|--------------------------|
| Signal | Haplotype-length asymmetry around an allele [1] | Site-frequency-spectrum distortion [1] |
| Within vs across populations | Within one population, derived vs ancestral [1] | Within one population, allele frequencies |
| Optimal sweep stage | Incomplete/ongoing sweep (intermediate frequency) [1] | Completed sweeps / frequency skew |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `extendedHaplotypes` | `IReadOnlyList<string>` | required | Extended haplotype per core-carrying chromosome (`CalculateEhh`) | non-null |
| `haplotypes` | `IReadOnlyList<string>` | required | Phased haplotypes, one allele char per marker (`CalculateIHS`) | non-null, equal length = positions.Count, core allele ∈ {'0','1'} |
| `positions` | `IReadOnlyList<int>` | required | Physical marker positions | non-null, strictly increasing, indexed parallel to haplotype chars |
| `coreIndex` | `int` | required | Index of focal SNP | 0 ≤ coreIndex < positions.Count |
| `options` | `IhsOptions?` | Voight defaults | `MinEhh` 0.05, `IncludeEdges` false, `MinMaf` 0.05 (strict `>`), `GapScale` 20000, `MaxGap` 200000 (null = off) [1][3][5] | MinEhh ∈ [0,1), MinMaf ∈ [0,0.5], gaps > 0 |
| `mapPositions` | `IReadOnlyList<double>?` | null | Genetic-map positions to integrate over (physical `positions` still drive the gap rules) | non-decreasing, same length |
| `options.IsAccessible` (`IhsOptions`, `XpEhhOptions`) | `IReadOnlyList<bool>?` | null | Genome accessibility mask, element i = base at 1-based position i + 1 (scikit-allel `is_accessible`). The step between neighbouring markers is scaled by (accessible bases from the left marker, inclusive, to the right marker, exclusive) / physical gap and `GapScale` is **not** applied; `MaxGap` still tests the physical gap [5] | length > last position, positions ≥ 1; iHS and scikit-allel XP-EHH only (iHH12 and selscan XP-EHH throw) | The mask is copied when the options are built.
| `scores` | `IReadOnlyList<(double Unstandardized, double DerivedAlleleFrequency)>` | required | iHS values with derived freq (`StandardizeIHS`) | non-null |
| `binCount` | `int` | 20 | Equal-width derived-frequency bins over [0,1] | ≥ 1; default width 0.05 (free parameter: rehh 0.025, scikit-allel similar-sized allele-count bins) |
| `standardizedScores` | `IReadOnlyList<double>` | required | Per-SNP standardized iHS in genomic order (`ScanForSelection`) | non-null |
| `windowSize` | `int` | 50 | Consecutive scored SNPs per window | ≥ 1; Voight used 50 [1] |
| `extremeThreshold` | `double` | 2.0 | \|iHS\| above which a SNP is extreme | finite, ≥ 0 |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `CalculateEhh` → | `double` | EHH ∈ [0,1] |
| `IhsResult.UnstandardizedIHS` | `double` | ln(iHH_A/iHH_D) (Voight sign) [1]; NaN when undefined |
| `IhsResult.IhhAncestral` / `IhhDerived` | `double` | Integrated EHH areas; NaN when undefined (one chromosome, no decay before an edge, gap > MaxGap) |
| `IhsResult.DerivedAlleleFrequency` | `double` | Frequency of derived core allele |
| `StandardizeIHS` → | `IReadOnlyList<double>` | Frequency-binned z-standardized iHS, input order |
| `SelectionScanWindow` | record | WindowIndex, SnpCount, ExtremeCount, ProportionExtreme (|iHS|>2) |

### 3.3 Preconditions and Validation

Indexing is 0-based. Core alleles use the polarized encoding `'0'` = ancestral, `'1'` = derived;
any other core character throws `ArgumentException`. Null inputs throw `ArgumentNullException`;
`coreIndex` out of range or an invalid option throws `ArgumentOutOfRangeException`; inconsistent
haplotype lengths, non-increasing positions or a monomorphic focal SNP (only one allele present)
throw `ArgumentException`. `binCount` and `windowSize` below 1 throw `ArgumentOutOfRangeException`.
An empty EHH sample returns 0; a single-chromosome sample returns EHH = 1.

Undefined results are NaN, never a fabricated 0 (scikit-allel `ihs`, rehh): an allele carried by a
single chromosome (no pair), EHH not decayed to the cutoff before the first/last marker (unless
`IncludeEdges`; Voight "no iHS value was reported"), a gap above `MaxGap` met by the integration,
MAF ≤ `MinMaf`, or a zero iHH area. `StandardizeIHS` ignores NaN scores and returns NaN for them, and
for a bin with fewer than two scores or no spread; `ScanForSelection` skips NaN scores.

## 4. Algorithm

### 4.1 High-Level Steps

1. Partition chromosomes at the focal SNP into ancestral ('0') and derived ('1') sets.
2. For each set, walk outward in both directions, refining the haplotype classes marker by marker
   (EHH from the class counts, identical to `CalculateEhh` on the extended substrings).
3. Accumulate the trapezoidal area between consecutive markers (gaps rescaled by Voight's rule); stop
   a direction once EHH ≤ 0.05; NaN if the chromosome end or a gap > `MaxGap` is reached first.
4. Sum both directions to obtain iHH_A and iHH_D; return ln(iHH_A/iHH_D).
5. (Optional) Standardize scores within derived-allele-frequency bins.
6. (Optional) Scan SNP-ordered standardized scores in fixed windows, reporting the proportion
   with |iHS| > 2.

### 4.2 Decision Rules, Scoring, Reference Tables

| Constant | Value | Source |
|----------|-------|--------|
| EHH integration cutoff | 0.05 | Voight (2006) §M&M; rehh `limehh` default [1][4] |
| Extreme iHS threshold | 2.0 (|iHS| > 2) | Voight (2006) §M&M [1] |
| Default window size | 50 SNPs | Voight (2006) §M&M [1] |
| Default bin width | 0.05 (20 bins) | free parameter: Voight does not state it; rehh 3.2.3 default 0.025 |
| MAF filter | MAF > 0.05 | Voight (2006) M&M [1]; rehh `min_maf` (scikit-allel, selscan keep MAF = 0.05) |
| Gap rules | scale > 20 kb, drop > 200 kb | Voight (2006) M&M [1]; scikit-allel `gap_scale`/`max_gap`, selscan defaults [3][5] |

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `CalculateEhh` | O(n·L) | O(n) | n = chromosomes, L = window length (hashing substrings) |
| `CalculateIHS` | O(n·h) | O(n) | n = chromosomes, h = markers walked; incremental class refinement |
| `StandardizeIHS` | O(N) | O(N) | N = SNPs |
| `ScanForSelection` | O(N) | O(1) per window | single pass over standardized scores |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [PopulationGeneticsAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs)

- `PopulationGeneticsAnalyzer.CalculateEhh(IReadOnlyList<string>)`: EHH for one core-allele subset.
- `PopulationGeneticsAnalyzer.CalculateIHS(IReadOnlyList<string>, IReadOnlyList<int>, int, IhsOptions?, IReadOnlyList<double>?)`: full iHS pipeline → `IhsResult` (unstandardized ln(iHH_A/iHH_D)).
- `PopulationGeneticsAnalyzer.StandardizeIHS(IReadOnlyList<(double, double)>, int)`: frequency-binned z-standardization.
- `PopulationGeneticsAnalyzer.ScanForSelection(IReadOnlyList<double>, int, double)`: windowed proportion of |iHS|>2.

### 5.2 Current Behavior

EHH counts exact whole-window haplotype multiplicities, so any alphabet is accepted for flanking
markers; the core character is constrained to `'0'`/`'1'`, or is missing (the chromosome then belongs to neither core group). The characters `'.'` and `'?'` (`IhsOptions.MissingAlleles`) are missing alleles, handled by `IhsOptions.MissingData`: `AssumeShared` (default, scikit-allel `ihh01_scan`: a pair of chromosomes keeps sharing across a marker where either is missing; all pairs of the core allele stay in the denominator) or `ExcludeChromosome` (rehh `calc_ehh` / `update_hap`: a chromosome is removed from its haplotype group at the marker where it is missing, a group of one chromosome is never removed, EHH is 0 once fewer than two chromosomes remain). `CalculateEhh(haplotypes, handling)` and `CalculateEhhDecay` expose the same EHH. Without missing alleles both treatments are the plain EHH.
The implementation does **not** use the repository suffix tree: this is not a substring-search
problem. Two other public members exist besides the canonical pipeline:

- `CalculateIHS(ehh0, ehh1, positions)` integrates **precomputed** ancestral/derived EHH curves
  (trapezoids, no truncation, no filters) and returns ln(iHH_D/iHH_A) - the selscan / scikit-allel
  sign, opposite to the haplotype-based overload. Invalid curves throw; a zero area gives NaN.
  Backs the MCP tool `integrated_haplotype_score`.
- `ScanForSelection(regions, ...)` flags regions whose precomputed Tajima's D / Fst / iHS cross a
  threshold. P-values: 2·Φ(−|z|) for Tajima's D (pegas `tajima.test` `P.normal`; the beta P-value needs
  n and S, see `TestTajimasD`) and for standardized iHS (rehh `ihh2ihs` `LOGPVALUE`); **NaN for Fst** -
  a bare Fst has no sourced null distribution (the former z = 10·Fst was fabricated). The iHS
  direction text follows the selscan sign (positive = derived). Backs `scan_selection_signals`.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- EHH_c = Σ C(n_h,2)/C(n_c,2) [2][3] (= scikit-allel `ehh_decay`).
- iHH via trapezoidal rule, both directions, truncated at the cutoff [1][3][4]; no iHS when EHH has
  not decayed before a chromosome end or a gap > 200 kb is met; 20/g rescaling of 20-200 kb gaps;
  MAF > 5%; optional genetic-map integration [1][3][5].
- Unstandardized iHS = ln(iHH_A/iHH_D), Voight sign convention [1].
- Frequency-binned standardization (x − E_p)/SD_p [1] (= rehh `ihh2ihs`, sample SD).
- Genome-wide window summary by proportion of |iHS| > 2 [1].

**Intentionally simplified / assumed:**

- Standardization SD uses the sample (N−1) estimator (rehh; scikit-allel uses N); bin width defaults
  to 0.05 and is a parameter. Neither affects the unstandardized score.
- rehh's numeric iHH differs by design (it integrates EHH − limehh with linear interpolation to the
  cutoff crossing); this library follows Voight / selscan / scikit-allel, which agree exactly.

**Not implemented:**

- (none) - accessibility-based distances (scikit-allel `is_accessible`) are `IhsOptions.IsAccessible` / `XpEhhOptions.IsAccessible` (see 6.5).

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | SD estimator = sample (N−1) | Assumption | Magnitude only | accepted | ASM-02; Voight does not specify N vs N−1 |
| 2 | Default bin width 0.05 | Assumption | Choice of empirical neighbours | accepted | Voight does not state it; rehh 3.2.3 default is 0.025 (the earlier note "rehh 0.05" was wrong) |
| 3 | Sign = Voight ln(iHH_A/iHH_D) | Deviation (vs selscan) | Sign flip vs selscan | accepted | selscan reciprocal documented [3] |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Single chromosome carries core | EHH = 1 | one chromosome is trivially homozygous [3] |
| Empty EHH sample | EHH = 0 | no pairs; boundary of C(n,2) formula |
| Balanced decay | unstandardized iHS = 0 | INV-03 [1] |
| Monomorphic focal SNP | `ArgumentException` | iHS defined only for polymorphic SNPs [1] |
| Core allele ∉ {'0','1'} | `ArgumentException` | EHH defined on polarized biallelic core [1] |
| Singleton frequency bin / bin without spread | standardized = NaN | SD undefined or zero (rehh NA, scikit-allel NaN) |
| Allele carried by one chromosome | iHH, iHS = NaN | no pair, EHH undefined (scikit-allel NaN) |
| EHH has not decayed at the chromosome end | iHS = NaN (default) | "no iHS value was reported" [1]; `IncludeEdges` integrates to the edge |
| EHH exactly equal to the cutoff | integration stops | scikit-allel / selscan / rehh |
| Single marker, no flank | iHS = NaN | ln(0/0) undefined |

### 6.2 Limitations

Requires correctly phased, ancestral-state-polarized haplotypes; no phasing or polarization is
performed. Standardization needs a genome-scale set of SNPs to estimate stable per-bin E/SD;
small inputs give noisy standardized scores. No recombination-map estimation. XP-EHH and Rsb are separate methods (`ScanXpEhh`, `ScanRehh` + `CompareRehhPopulations`). The `ExcludeChromosome` integration uses this library's trapezoid rule on rehh's EHH curve (rehh integrates EHH - limehh with interpolation to the cutoff).

### 6.3 Missing alleles: reference agreement (2026-12-23, audit A17)

`AssumeShared`: 200 random haplotype matrices (8-40 haplotypes, 25-70 markers, 0-25 % missing calls, gaps up to 250 kb), every focal SNP with and without `IncludeEdges`: 4493 finite scores agree with scikit-allel 1.3.13 `ihs` (sign flipped) to 4.4e-16 and all non-finite positions coincide. `ExcludeChromosome`: 681,554 EHH values (both core alleles, both directions, all SNPs) compared with rehh 3.2.3 `calc_ehh(limhaplo = 2, limehh = 0)`; 644,452 agree to 5e-16 (466,028 of them from data with missing alleles). The other 816 values all lie at or beyond a marker where every chromosome of a multi-member haplotype group is missing: rehh's `update_hap` then deletes the group but its loop skips the next group and loses the alignment of the chromosome index, so rehh returns 0 where the documented rule (chromosomes with a missing value at the marker are removed) gives a positive EHH (e.g. 7 chromosomes, EHH 2/21, two more chromosomes missing at the next marker, rehh 0, documented rule 1/10). The documented rule is implemented.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
var haplotypes = new[] { "AA1GG", "AA1GG", "AA1GG", "TC0TC", "GA0AG", "CT0CA" };
var positions = new[] { 0, 10, 20, 30, 40 };
// The panel is tiny: the derived EHH never decays, so integrate to the edge.
var ihs = PopulationGeneticsAnalyzer.CalculateIHS(haplotypes, positions, coreIndex: 2,
    new PopulationGeneticsAnalyzer.IhsOptions { IncludeEdges = true });
// ihs.IhhAncestral == 10.0, ihs.IhhDerived == 40.0
// ihs.UnstandardizedIHS == ln(10/40) == -1.386294361
```

**Numerical walk-through:** The 3 derived chromosomes are identical, so EHH_D = 1 at every flank
marker; with positions spaced by 10, each direction contributes ½(1+1)·10 + ½(1+1)·10 = 20, so
iHH_D = 40. The 3 ancestral chromosomes are all distinct, so EHH_A = 0 at the first flank marker;
each direction contributes ½(1+0)·10 = 5 then truncates (EHH < 0.05), so iHH_A = 10. Hence
unstandardized iHS = ln(10/40) = ln(0.25) = −1.386294361, a strong negative score indicating a
long derived haplotype (candidate positive selection on the derived allele) [1].

### 7.2 Applications and Use Cases

- **Genome-wide sweep scans:** ranking SNPs by |iHS| and flagging windows with an excess of
  |iHS| > 2 to localize recent positive selection [1].

### 7.3 Related Tests, Evidence, or Documents

- Tests: [PopulationGeneticsAnalyzer_SelectionSignature_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Population/PopulationGeneticsAnalyzer_SelectionSignature_Tests.cs) — covers `INV-01`…`INV-06`
- Evidence: [POP-SELECT-001-Evidence.md](../../../docs/Evidence/POP-SELECT-001-Evidence.md)

### 7.4 Change History

| Date | Version | Changes |
|------|---------|---------|
| 2026-06-13 | 1.0 | Initial canonical iHS pipeline (POP-SELECT-001). |
| 2026-12-23 | 2.1 | R3-WP-E: `IsAccessible` option (scikit-allel `is_accessible`) for iHS and XP-EHH. |
| 2026-12-23 | 2.0 | B16 review: `IhsOptions` (edge rule, MAF filter, gap rules, cutoff), EHH ≤ cutoff, NaN for undefined values, incremental EHH, map positions; precomputed-curve overload validates input; fabricated Fst p-value removed. Verified against scikit-allel 1.3.13 and rehh 3.2.3. |

## 8. References

1. Voight BF, Kudaravalli S, Wen X, Pritchard JK. 2006. A Map of Recent Positive Selection in the Human Genome. PLoS Biology 4(3):e72. https://doi.org/10.1371/journal.pbio.0040072
2. Sabeti PC, Reich DE, Higgins JM, et al. 2002. Detecting recent positive selection in the human genome from haplotype structure. Nature 419:832–837. https://pubmed.ncbi.nlm.nih.gov/12397357/
3. Szpiech ZA, Hernandez RD. 2014. selscan: an efficient multi-threaded program to perform EHH-based scans for positive selection. Molecular Biology and Evolution 31(10):2824–2827. https://doi.org/10.1093/molbev/msu211
4. Gautier M, Klassmann A, Vitalis R. rehh package vignette. CRAN. https://cran.r-project.org/web/packages/rehh/vignettes/rehh.html
5. Miles A et al. scikit-allel 1.3.13 `allel.ihs`, `allel.ehh_decay`, `allel/opt/stats.pyx` (`ihh01_scan`, `ssl2ihh`), `compute_ihh_gaps`.

### 6.5 Accessibility-based distances (2026-12-23, R3-WP-E)

scikit-allel 1.3.13 `compute_ihh_gaps` (read from the installed source): with `is_accessible` the genetic or physical step `diff(map_pos)` is multiplied by `accessible_gaps / physical_gaps`, where `accessible_gaps[i-1] = count_nonzero(is_accessible[pos[i-1]-1 : pos[i]-1])`; this **replaces** the `gap_scale` rescaling (`elif`), and `max_gap` is applied afterwards to the physical gaps. Only `ihs` and `xpehh` call it. `IhsOptions.IsAccessible` and `XpEhhOptions.IsAccessible` implement exactly this inside `IntegrateWithStepper` (prefix sums of the mask, cached per mask object). They are rejected for `CalculateIhh12` and for the selscan XP-EHH method, where the sources define no accessibility rule. Oracle: scikit-allel `ihs` (`min_maf` 0, `include_edges`, sign reversed) and `xpehh` with random masks, random `gap_scale` / `max_gap`, 4 x 60 data sets (3,432 iHS and 7,650 XP-EHH values, relative difference 1e-9 or better); fixed values in `PopulationGeneticsAnalyzer_Accessibility_Tests`.

### 6.4 Selection scans beyond phased iHS: unphased iHS, nSL, iHH12, XP-EHH, Rsb (2026-12-23, audit A18-A20)

All of them reuse the EHH steppers, the trapezoid integration and the stopping rules of section 4 (`IntegrateWithStepper`); only the haplotype
grouping, the integration range or the combination of the integrals differs. Source: `PopulationGeneticsAnalyzer.SelectionScans.cs`
(selscan / scikit-allel based) and `PopulationGeneticsAnalyzer.RehhScan.cs` (rehh port).

| Method | Definition | Oracle and agreement |
|--------|-----------|----------------------|
| `CalculateUnphasedIHS` | selscan MLG: individuals grouped by identical 0/1/2 genotype strings from the core; iHH0 / iHH2 integrate the homozygous classes to `MinEhh`, ciHH0 / ciHH2 the complements over the whole run; score = ln(iHH2/ciHH2) or -ln(iHH0/ciHH0), the larger positive side; natural log | selscan 3.2.0 `--unphased`, 3 x 60 data sets, 3698 finite values, identical skipped markers, 1.1e-5 (printed digits) |
| `CalculateNsl` | scikit-allel `nsl`: SL = mean shared suffix length of pairs of core-allele chromosomes, no cutoff, core counted per direction (SL = 2 + sum of EHH on each side); ln(SL_derived / SL_ancestral), opposite sign to Voight's iHS | scikit-allel 1.3.13, 60 data sets with missing alleles, 1464 values, 1.9e-15. The selscan convention (`NslOptions.Convention = Selscan`, positions overload) is a second row below |
| `CalculateNsl` (`Selscan`) | selscan 3.2.0 `--nsl` (`calc_ehh_unidirection`): after the loader removes SNPs with minor allele count below `MinMaf`·N·(1-1e-9) (unless `KeepLowFreq`), each core allele's EHH curve is integrated by the trapezoid rule against the SNP index (step 1 x min(1, `GapScale`/gap)), no EHH cutoff, until every chromosome is unique, `MaxExtend` SNPs (default 100) or the chromosome end (NaN unless `IncludeEdges`); NaN across a gap above `MaxGap` and when an allele has one chromosome; score = ln(ihh_derived/ihh_ancestral) | selscan 3.2.0 `--nsl`, 4 x 40-120 random data sets with random `--maf`, `--keep-low-freq`, `--trunc-ok`, `--max-extend-nsl`, `--gap-scale`, `--max-gap`, 13,600 finite scores, identical skipped markers, 4.9e-6 relative (printed digits). It differs from the scikit-allel definition by half a step per side at the stopping marker plus the gap, MAF-panel and extent rules |
| `CalculateIhh12` | selscan: EHH12 = [sum C(n_h,2) - C(n1,2) - C(n2,2) + C(n1+n2,2)] / C(N,2) over all chromosomes, 1 at the core, trapezoid-integrated | selscan 3.2.0 `--ihh12`, 3 x 60 data sets, 2661 values, 5e-7 relative |
| `ScanXpEhh` (`ScikitAllel`) | ln(iHH1/iHH2), each population's whole-sample site-inclusive EHH integrated to its own cutoff | scikit-allel 1.3.13 `xpehh`, 40 data sets, 833 values, 2.8e-17 |
| `ScanXpEhh` (`Selscan`) | both populations integrated over the range where the pooled EHH exceeds the cutoff, first EHH = core homozygosity; sites monomorphic in the pooled sample removed beforehand | selscan 3.2.0 `--xpehh`, 3 x 50 data sets, 2915 values, 4.4e-6 relative |
| `ScanRehh`, `StandardizeRehhIhs`, `CompareRehhPopulations` | rehh 3.2.3 `scan_hh` (iHH of both alleles, iES, inES; phased and unphased by individuals), `ihh2ihs`, `ines2rsb` (median centre), `ies2xpehh` (mean centre); `integrate` with interpolated last segment, lower bound, `scaleGap` cap, `maxGap`, border discard | rehh 3.2.3, ~130 data sets, ~60,000 values, 1e-9 relative |

Limitations: rehh's `update_hap` mishandles the group after a wholly missing haplogroup (the documented removal is implemented; such data sets are excluded from the comparison); selscan's iHH12 and XP-EHH define no missing alleles, so they are rejected; scikit-allel returns infinities for a zero iHH where this library returns NaN.
