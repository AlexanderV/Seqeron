# Minimal/Molecular Residual Disease (MRD) Detection

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology |
| Test Unit ID | ONCO-MRD-001 |
| Related Projects | Seqeron.Genomics.Oncology |
| Implementation Status | Implemented (panel rule; INVAR2 detection stage) |
| Last Reviewed | 2026-12-22 |

## 1. Overview

Tumour-informed minimal/molecular residual disease (MRD) detection asks whether circulating tumour DNA
(ctDNA) is present in a post-treatment plasma sample, using a panel of patient-specific somatic variants
first identified in the patient's own tumour. A bespoke set of (up to 16) clonal somatic SNVs is tracked in
plasma; the sample is called **MRD-positive when at least two of the tracked variants are detected** [1][2].
This is a probabilistic detection decision, not an exact measurement: ctDNA shedding is Poisson-limited at
the molecule level [2][5], so the algorithm also reports the integrated mutant allele fraction across loci
[3] and the panel-level Poisson detection probability. It is used for post-surgical/treatment surveillance,
where MRD-positivity is strongly associated with relapse [1].

## 2. Scientific / Formal Basis

### 2.1 Domain Context

After curative-intent treatment, residual tumour cells may shed ctDNA into plasma at very low allele
fractions (0.01%–0.1% VAF) [2]. A tumour-naive panel rarely covers enough of a given patient's mutations to
detect signal this low; a **tumour-informed** approach instead selects the patient's own clonal somatic SNVs
from tumour whole-exome sequencing and tracks exactly those loci, so signal can be integrated across many
informative reads [2][3].

### 2.2 Core Model

Let the panel be `m` tracked patient-specific markers. For each marker `i` let `a_i` be its plasma
alternate (mutant) supporting reads and `t_i` its total covering reads.

- **Per-locus detection:** marker `i` is *detected* when `a_i ≥ r_min` (minimum supporting reads) [3].
- **Panel call (positivity rule):** let `D = Σ_i 1[a_i ≥ r_min]` be the number of detected markers. The
  sample is **MRD-positive ⟺ D ≥ τ**, with `τ = 2` by default: "Plasma samples with at least two
  tumor-specific SNVs are defined as ctDNA-positive." [1][4]
- **Integrated mutant allele fraction (IMAF):** depth-weighted (read-pooled) plasma VAF across loci,
  `IMAF = (Σ_i a_i) / (Σ_i t_i)` [3].
- **Panel-level Poisson detection probability:** `p = 1 − e^(−n·f·m)` where `n` = haploid genome
  equivalents, `f` = ctDNA VAF (here IMAF), `m` = number of tracked mutations [2]. This reuses the
  ONCO-CTDNA-001 primitive `CtDnaDetectionProbability` (p = 1 − e^(−n·d·k)) with `k = m`.

#### INVAR ctDNA signal (port of INVAR2)

Beside the read-pooled IMAF, the analyzer ports the detection part of INVAR2 [3][6]. A tracked locus `i` has plasma mutant reads
`M_i`, depth `R_i`, tumour allele fraction `AF_i` and a background error rate `e_i`; `p` is the ctDNA fraction of the sample.

- **Background rates** (`calculateBackgroundError`, `errorTableComplementaryClasses`): from off-target positions, per mutation class
  and trinucleotide `e = Σ mutant reads / Σ depth of the trinucleotide` over records that pass the locus-noise and both-strands filters,
  complementary classes merged on the pyrimidine strand. `e = 0` is replaced by `1/BACKGROUND_DP`.
- **Mixture model** (`calc_log_likelihood`): a read is mutant with probability `q_i = p·g_i + e_i·(1−p)`, `g_i = AF_i·(1−e_i) + (1−AF_i)·e_i`.
  INVAR2 has **one row per read** (`DP = 1`), so `logL(p) = Σ_i [M_i·log(q_i) + (R_i−M_i)·log(1−q_i)] / Σ_i R_i`: a mean over reads.
- **ML fraction `p̂`** (`estimate_p_EM`): E-step `Z0_i = (1−g_i)p / ((1−g_i)p + (1−e_i)(1−p))`, `Z1_i = g_i·p / (g_i·p + e_i(1−p))`;
  M-step `p = Σ(M_i·Z1_i + (R_i−M_i)·Z0_i) / ΣR_i`; start 0.01, 200 iterations.
- **Statistic (`INVAR_SCORE`)**: `LR = logL(p̂) − logL(0)`.
- **IMAFv2** (`calculateIMAFv2`): reads are pooled per mutation class + trinucleotide `c`,
  `bs_c = max(0, ΣM/ΣR − e_c)`, `IMAFv2 = Σ_c bs_c·R_c / Σ_c R_c`. Subtracting per locus instead overestimates, because the
  negative differences of single loci are cut off.
- **With fragment sizes** (`calc_likelihood_ratio_with_RL`): with `P0(L)`, `P1(L)` the probability of length `L` in normal and tumour
  cfDNA, `L0 = (1−e)·P0·(1−p) + (1−g)·P1·p`, `L1 = e·P0·(1−p) + g·P1·p`, `logL = Σ[M·log L1 + (1−M)·log L0]/n`, EM alike. If the EM result
  is worse than `p = 0`, the EM restarts at 1e−5 and a two-stage 1000-point grid search over `[0, p]` replaces it, so `LR ≥ 0`.
  `onlyWeighMutants` gives wild-type molecules the uniform probability `1/(max−min+1)` in both profiles.
- **Fragment lengths** (`equaliseSizeCounts`, `resample`): lengths come from a separate pass over the alignments. Per locus and read kind
  (mutant / wild type) they are matched to the pileup count: equal numbers unchanged, surplus sampled without replacement, shortage sampled
  with replacement; a kind without any length contributes no read. Then (`doMain`) the reads of the passing loci are sorted by position and
  length and every second one is kept, one per read pair.
- **Size profile** (`estimate_real_length_probability`): R `density(length, weights = count/Σcount, adjust, from = min−0.5, to = max+0.5)`
  (Gaussian kernel, `bw.nrd0` of the distinct lengths [8][9], 512 points), linearly interpolated and integrated over `[L−0.5, L+0.5]`. The
  masses are **not** renormalised. The mutant molecules of the sample itself are removed from the pooled counts first (`leaveOneOutFilter`).
- **Outlier suppression** (`repolish`): on the `n` loci with passing filters, `AF ≤ 0.01` and at most 10 mutant reads,
  `P = max(EM, Σ M_i·AF_i / Σ R_i·AF_i)` (0 without a mutant read). A locus is an outlier when `P(X ≥ M_i | R_i, P) ≤ α/n`.
- **Pileup filters** (`formatAndAnnotateMutations.R`, `createMutationsTable.R`), per record (sample, position, alternate allele): depth ≥ 2; MQSB
  present and > 0.01; no soft-masked (lower-case) allele; depth < 1500 (pipeline 500); not in the population database; ≥ 5 reference reads
  (pipeline 1); off-target COSMIC variants dropped. On the records left, a position is blacklisted when the cohort shows ≥ 3 alternate alleles
  there, the weakest with ≥ 2 reads summed over the samples (`createMultiallelicBlacklist`).
- **Locus noise** (`createLociErrorRateTable`): over the samples of other patients `e = Σ(ALT_F+ALT_R)/Σ DP`; a locus passes when signal
  occurs in fewer than `controlProportion` of the **distinct** samples and `e < maxBackgroundAF`; without coverage it fails.
  Both-strands filter: `ALT_F > 0 & ALT_R > 0`, or no alt read.
- **Detection cut-off** (`cutPointGLRT`): the ROC cut-point that maximises `min(Sp, Se)` over patient and control scores gives a
  specificity; the type-7 quantile of the control scores at that specificity is the threshold (`1e−31` instead of 0). Controls are samples at
  other patients' loci, 10 scores each (1 + 9 bootstrap resamples), without samples at contamination risk (own pooled AF above threshold).
- **Final call per sample** (`getIFPatientData`, `scaleInvarScores`): without mutant reads IMAF and score are 0;
  `ADJUSTED_IMAF = max(IMAF, 1/DP)`; `DETECTED = score ≥ cut-off`, separately with and without sizes; `SPECIFICITY` = share of the
  control scores strictly below the score; `LOW_SENSITIVITY = DP < 20 000 and not DETECTED (with sizes)`. Control scores of samples whose own
  `ADJUSTED_IMAF` exceeds 0.01 and controls with at most 20 000 reads are left out.

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | A tracked marker contributes ctDNA signal only via mutant reads above background | Background errors counted as signal inflate the detected count and IMAF |
| ASM-02 | Tracked markers are clonal, patient-specific, and independent | Subclonal/shared (e.g. CHIP) markers can bias the call (handled upstream) |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | MRD-positive ⟺ `D ≥ τ` (default 2) | direct from the calling rule [1][4] |
| INV-02 | `0 ≤ D ≤ m` | `D` counts a subset of the `m` markers |
| INV-03 | `IMAF ∈ [0, 1]` | `IMAF = Σa / Σt` with `0 ≤ a_i ≤ t_i` |
| INV-04 | `p = 1 − e^(−n·f·m) ∈ [0, 1]`, non-decreasing in `m` | exponential of a non-negative rate [2] |
| INV-05 | Longitudinal order preserved; `FirstPositiveIndex` = earliest positive (or −1) | sequential scan of timepoints |
| INV-06 | `IMAFv2 ≥ 0`; a context with pooled VAF ≤ background contributes 0 | `max(0, VAF − e)` then depth-weighted mean [6] |
| INV-07 | Pure-background sample ⇒ `p̂ ≈ 0` and `LR ≈ 0` (not detected) | at `p=0`, `q_i = e_i` is the MLE for background-only reads [6] |
| INV-08 | `LR` is monotone non-decreasing in injected ctDNA signal | larger true `p` raises `logL(p̂)` while `logL(0)` is fixed [6] |
| INV-09 | AF-weighted `LR` ≥ flat-pooled (mean-AF) `LR` on the same data | per-locus AF concentrates signal at high-SNR loci [3][6] |
| INV-10 | Short-tumour-fragment size-weighted `LR` ≥ no-size `LR` on the same molecules | short fragments have higher `P1` ⇒ up-weighted toward the tumour state [6] |
| INV-11 | Flat size profile (`P1 == P0`) ⇒ size-weighted `LR` == no-size `LR` | the size factor cancels in `L0`/`L1` [6] |
| INV-12 | A locus whose mutant-read count gives a binomial tail ≤ `α/n` (`n` = loci used for `P`) is flagged as an outlier | one-sided `binom.test(..., "greater")` vs Bonferroni threshold [6] |
| INV-13 | Estimated `e = Σ(ALT_F+ALT_R)/Σ DP`; locus passes noise filter ⟺ `signalFrac < proportion` AND `e < maxBg` | control-pooled allele fraction and recurrence rule [6] |
| INV-14 | Both-strands pass ⟺ (`ALT_F>0` AND `ALT_R>0`) OR no alt reads | strand-bias filter [6] |
| INV-15 | Kernel size masses are non-negative, sum to the share of reads in the window (≈ 1 if all are inside), and are unimodal around a single observed mode | Gaussian kernel ∫K=1, no renormalisation [6][8] |
| INV-16 | `LR` and `p̂` do not depend on the order of loci/molecules, nor on splitting a locus into reads | sums over reads [6] |
| INV-17 | With-size `LR ≥ 0` | grid search includes `p = 0` [6] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| tumorMarkers | IEnumerable\<TumorMarker\> | required | Patient-specific tracked markers with plasma reads | non-null, non-empty |
| positivityThreshold | int | 2 | Min detected variants to call positive (τ) | ≥ 1 |
| minSupportingReads | int | 1 | Min alt reads for a marker to count as detected (r_min) | ≥ 1 |
| genomeEquivalents | int | 0 | Sequenced haploid genome equivalents n for panel Poisson p | ≥ 0 |
| loci (EstimateInvarSignal) | IEnumerable\<InvarLocus\> | required | Tracked loci with plasma reads, tumour AF, background rate; optional `BackgroundDepth`, `MutationContext`, filter flags | non-null; ≥1 informative locus (AF>0, filters passed) |
| onlyWeighMutants | bool | false | Size-weight only mutant molecules (INVAR2 script default false, pipeline true) | |
| bandwidthAdjust | double | 0.03 | Multiplier of `bw.nrd0` (INVAR2 script default 0.03, pipeline 0.25) | > 0 |
| detectionThreshold | double | 0 | Min GLRT statistic (per read) to call ctDNA-positive; from `CalibrateInvarDetectionThreshold` | ≥ 0 |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| Status | MrdStatus | Positive when `D ≥ τ`, else Negative |
| DetectedVariantCount | int | `D` — markers with alt reads ≥ r_min |
| TrackedVariantCount | int | `m` — panel size |
| IntegratedMutantAlleleFraction | double | IMAF = Σalt / Σtotal across loci |
| DetectionProbability | double | Panel Poisson `p = 1 − e^(−n·IMAF·m)` |
| InvarSignalResult.IntegratedMutantAlleleFractionV2 | double | Background-subtracted, depth-weighted aggregate tumour fraction (IMAFv2) |
| InvarSignalResult.EstimatedTumorFraction | double | ML ctDNA fraction `p̂` (EM) under the AF-weighted mixture |
| InvarSignalResult.LikelihoodRatio | double | GLRT statistic `logL(p̂) − logL(0)`, mean per read (`INVAR_SCORE`) |
| InvarSignalResult.Detected | bool | `LR ≥ max(detectionThreshold, 1e−31)` AND ≥1 mutant read present |
| InvarSignalResult.LocusCount | int | Number of informative loci (AF > 0) |

### 3.3 Preconditions and Validation

`tumorMarkers` null → `ArgumentNullException`; empty → `ArgumentException`. `positivityThreshold < 1`,
`minSupportingReads < 1`, or `genomeEquivalents < 0` → `ArgumentOutOfRangeException`. Read counts use
1-based positions for display only. Every record with read counts (markers, INVAR loci, control and off-target observations) must
satisfy `0 ≤ alt ≤ total` (sum of both strands where given), otherwise `ArgumentException`.
`TrackVariantsOverTime` validates each timepoint panel by delegating to `DetectMRD` (null/empty panel
throws).

## 4. Algorithm

### 4.1 High-Level Steps

1. For each tracked marker, decide detection: `a_i ≥ r_min`.
2. Accumulate `D` (detected count), `Σa`, `Σt`, and panel size `m`.
3. Compute `IMAF = Σa / Σt` (0 if `Σt = 0`).
4. Compute panel Poisson `p = 1 − e^(−n·IMAF·m)`.
5. Call MRD-positive iff `D ≥ τ`.
6. Longitudinal: repeat per timepoint in order; record the earliest positive index.

INVAR (order of the INVAR2 pipeline):

0. `FilterInvarPileup` on the pileup records of the whole cohort.
1. `EstimateContextBackgrounds` (off-target records) → `e`, depth and context key per locus.
2. `EstimateLocusBackground`, `PassesBothStrandsFilter` → filter flags of each `InvarLocus`.
3. `SuppressOutlierLoci` → loci with `OutlierPass` set.
   `MatchFragmentSizesToPileup` → sized reads, `SelectInvarMolecules` → molecules and informative read count.
4. `EstimateInvarSignal` (loci) and/or `EstimateInvarSignalWithSize` (molecules of the passing loci, `FragmentSizeProfile.FromKernelDensity`
   on counts corrected by `ExcludeSampleMutantMolecules`).
5. `ScoreInvarControl` for the controls, `CalibrateInvarDetectionThreshold` → `detectionThreshold`.
6. `CallInvarSamples` for a cohort: contamination filter, calibration and the final call of every patient sample in one step.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

- Positivity threshold `τ = 2` (default), per Reinert 2019 / Signatera [1][4].
- Panel size guidance: ≤ 8 tracked SNVs compromises sensitivity at ≤ 0.1% VAF; the assay targets 16 [2].
- Poisson detection: `p = 1 − e^(−n·f·m)` (white paper Figure 2) [2].

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| DetectMRD | O(m) | O(1) | single pass over `m` markers |
| TrackVariantsOverTime | O(T·m) | O(T) | T timepoints, m markers each |
| EstimateInvarSignal | O(m·I) | O(m) | I = EM iterations (200); m informative loci |
| EstimateInvarSignalWithSize | O(r·I) | O(r) | r molecules; + 2000 likelihood evaluations when the grid search is needed |
| IntegratedMutantAlleleFractionV2 | O(m) | O(1) | single pass over loci |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [OncologyAnalyzer.CtdnaMrdChip.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs)

- `OncologyAnalyzer.DetectMRD(...)`: tumour-informed panel-level MRD call (≥2 detected ⇒ positive).
- `OncologyAnalyzer.TrackVariantsOverTime(...)`: longitudinal per-timepoint MRD with first-positive index.
- `OncologyAnalyzer.IsVariantDetected(...)`: per-locus presence (alt reads ≥ minSupportingReads).
- `OncologyAnalyzer.FilterInvarPileup(...)`: pileup record filters and multiallelic blacklist
  ([OncologyAnalyzer.InvarPileup.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.InvarPileup.cs)).
- `OncologyAnalyzer.MatchFragmentSizesToPileup(...)`, `SelectInvarMolecules(...)`: fragment lengths per pileup read, one read per molecule (same file).
- `OncologyAnalyzer.EstimateContextBackgrounds(...)`: background rates per mutation class and trinucleotide.
- `OncologyAnalyzer.EstimateLocusBackground(...)`, `PassesBothStrandsFilter(...)`, `IsInvarContaminationRisk(...)`: INVAR filters.
- `OncologyAnalyzer.SuppressOutlierLoci(...)`: patient-specific outlier suppression.
- `OncologyAnalyzer.IntegratedMutantAlleleFractionV2(...)`: IMAFv2.
- `OncologyAnalyzer.EstimateInvarSignal(...)`: score without sizes; `EstimateInvarSignalWithSize(...)`: score with sizes.
- `OncologyAnalyzer.FragmentSizeProfile.FromKernelDensity(...)`: INVAR2 size profile; `ExcludeSampleMutantMolecules(...)`: leave-one-out
  counts; the constructor builds an unsmoothed `count/total` histogram (not used by INVAR2).
- `OncologyAnalyzer.ScoreInvarControl(...)`, `CalibrateInvarDetectionThreshold(...)`: detection cut-off from controls.
- `OncologyAnalyzer.CallInvarSamples(...)`: final call per sample
  ([OncologyAnalyzer.InvarSampleCalls.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.InvarSampleCalls.cs)).
- Shared statistics: `StatisticsHelper.BandwidthNrd0`, `WeightedGaussianKernelDensity`, `BinomialUpperTail`, `SampleQuantileType7`;
  context folding: `ClassifySbsContext` (ONCO-SIG-001).
- Reuses `OncologyAnalyzer.CtDnaDetectionProbability(...)` (ONCO-CTDNA-001) for the panel Poisson `p`.

### 5.2 Current Behavior

The panel-level positivity rule and IMAF are computed in a single pass. The Poisson detection probability is
delegated to the existing ctDNA primitive (no duplicated formula). No substring/pattern search is involved,
so the repository suffix tree is **not applicable** (markers are matched positionally by the caller, not by
sequence search).

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Panel positivity rule `D ≥ 2` ⇒ MRD-positive [1][4].
- IMAF = depth-weighted plasma VAF across loci [3].
- Panel Poisson detection `p = 1 − e^(−n·f·m)` [2].
- INVAR2 detection stage as listed in §2.2, compared with the original R code (`tools/review/oracles/B25/mrd_invar2_oracle.R`,
  `mrd_invar2_calls_oracle.R`, `mrd_invar2_pileup_oracle.R`,
  `mrd_invar2_size_sampling_oracle.R`).

**Conventions of this library (INVAR2 has no equivalent):**

- Zero background rate with unknown `BackgroundDepth`: one error in the informative depth of the sample.
- Loci without a `MutationContext` are contexts of their own in IMAFv2.
- A size likelihood of 0 is floored at the smallest double before the logarithm (R gives ±∞).
- `CallInvarSamples` without sized scores: the calls and `LowSensitivity` rest on the scores without sizes (INVAR2 always has both).
- Resampling of fragment lengths uses the seed of the caller. INVAR2 sets none, so sampled reads agree with it in distribution, not one by one.
- Parameter defaults follow the R functions/scripts; `nextflow.config` overrides are named in the XML docs.
- The per-variant *detected* flag of `DetectMRD` is a supporting-read cut-off (`r_min`, default 1), see §5.4.

**Not implemented:**

- CHIP/germline filtering of markers; **users should rely on:** ONCO-CHIP-001 (`FilterCHIP`).
- Pileup generation (`samtools mpileup`), reading fragment lengths from BAM files, and the lookup of COSMIC / 1000 Genomes entries: the
  records come with depth, MQSB, annotations and lengths.
- INVAR2 report columns outside the call: genome mass on the sequencer, dPCR detectability, threshold-effect table, mutation tracking, plots.
- Signatera's per-variant confidence model: proprietary, parameters unpublished.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Per-locus detection = alt reads ≥ r_min | Assumption | Affects per-variant flag, not the ≥2 panel rule | accepted | r_min is a tunable parameter (default 1); see Evidence §Assumptions |
| 2 | Zero background without `BackgroundDepth` → 1/(informative sample depth) | Convention | Pass `BackgroundDepth` to reproduce INVAR2 | accepted | rejected when that depth is 1 |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Exactly 1 detected | MRD-negative | below τ = 2 [1][4] |
| 0 detected | MRD-negative | no signal |
| All total reads = 0 | IMAF = 0, p = 0 | no informative reads |
| Empty panel | ArgumentException | nothing to interrogate |
| Negative alt reads, or alt > total | ArgumentException | not a possible pileup record |
| INVAR sample not detected with < 20 000 informative reads | `LowSensitivity` = true | negative result inconclusive [6] |
| Custom τ = 1 | single detected ⇒ positive | parameterized threshold |
| Fragment length outside the size window, or probability 0 in both profiles | ArgumentException | INVAR2 stops [6] |
| Fewer than two distinct lengths in a kernel profile | every probability 0 | INVAR2 `length(counts) > 1` guard [6] |
| No locus qualifies for the outlier estimate | every covered locus is an outlier | `α/0 = ∞` in `repolish` [6] |
| Pileup has reads of a kind, but no fragment length in the window | those reads are missing | `equaliseSizeCounts` groups existing fragments only [6] |
| Locus without control coverage | rate NaN, noise filter fails | R `0/0` [6] |

### 6.2 Limitations

`DetectMRD` does not model sequencing error per locus (use the INVAR estimators for that); with very few tracked markers
(≤ 8) low-VAF MRD may be missed [2]. The algorithm assumes markers are clonal and patient-specific;
CHIP/germline contamination must be removed upstream. The Poisson `p` is informative only when
`genomeEquivalents` (n) reflects the sequenced input.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
var panel = new[]
{
    new OncologyAnalyzer.TumorMarker("1", 100, "A", "T", 3, 200),
    new OncologyAnalyzer.TumorMarker("2", 200, "C", "G", 1, 150),
    new OncologyAnalyzer.TumorMarker("3", 300, "G", "A", 0, 180),
};
OncologyAnalyzer.MrdResult mrd = OncologyAnalyzer.DetectMRD(panel);
// DetectedVariantCount = 2  (loci 1 and 2 have alt reads), Status = Positive,
// IMAF = (3+1+0)/(200+150+180) = 4/530 ≈ 0.0075472.

// INVAR score (background rate e per locus):
var loci = new[]
{
    new OncologyAnalyzer.InvarLocus(5, 1000, 0.4, 0.001),  // alt, total, tumourAF, background
    new OncologyAnalyzer.InvarLocus(5, 1000, 0.4, 0.001),
    // ... many loci ...
};
OncologyAnalyzer.InvarSignalResult inv = OncologyAnalyzer.EstimateInvarSignal(loci);
// EstimatedTumorFraction p̂ ≈ injected ctDNA fraction; LikelihoodRatio is a mean per read; Detected when LR ≥ threshold.
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [OncologyAnalyzer_DetectMRD_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_DetectMRD_Tests.cs) — covers `INV-01`..`INV-17`
- Evidence: [ONCO-MRD-001-Evidence.md](../../../docs/Evidence/ONCO-MRD-001-Evidence.md)
- Related algorithms: [CtDNA_Analysis](../Oncology/CtDNA_Analysis.md)

## 8. References

1. Reinert T, Henriksen TV, Christensen E, et al. 2019. Analysis of Plasma Cell-Free DNA by Ultradeep Sequencing in Patients With Stages I to III Colorectal Cancer. *JAMA Oncology* 5(8):1124–1131. https://pubmed.ncbi.nlm.nih.gov/31070691/ (DOI:10.1001/jamaoncol.2019.0528)
2. Natera Inc. 2020. A personalized, tumor-informed approach to detect molecular residual disease with high sensitivity and specificity (Signatera analytical-validation white paper). https://www.natera.com/wp-content/uploads/2020/11/Oncology-Clinical-A-personalized-tumor-informed-approach-to-detect-molecular-residual-disease-SGN_SR_WP.pdf
3. Wan JCM, Heider K, Gale D, et al. 2020. ctDNA monitoring using patient-specific sequencing and integration of variant reads. *Science Translational Medicine* 12(548):eaaz8084. https://www.science.org/doi/10.1126/scitranslmed.aaz8084 (DOI:10.1126/scitranslmed.aaz8084)
4. Tumor-informed ctDNA MRD review (quotes the Reinert/Signatera 16-SNV, ≥2-positive rule, Table 1). PMC9265001. https://pmc.ncbi.nlm.nih.gov/articles/PMC9265001/
5. Avanzini S, et al. 2020. A mathematical model of ctDNA shedding predicts tumor detection size. *Science Advances* 6(50):eabc4308. https://doi.org/10.1126/sciadv.abc4308
6. Rosenfeld lab (nrlab-CRUK). INVAR2 — restructured INVAR pipeline (reference implementation of [3]). `R/shared/detectionFunctions.R`, `R/4_detection/generalisedLikelihoodRatioTest.R`, `R/3_outlier_suppression/outlierSuppression.R`, `R/3_outlier_suppression/sizeCharacterisation.R`, `R/1_parse/onTargetErrorRatesAndFilter.R`, `R/1_parse/createOnTargetMutationsTable.R`, `R/5_analysis/analysisCalculations.R`. https://github.com/nrlab-CRUK/INVAR2
7. López-Ratón M, Rodríguez-Álvarez MX, Cadarso-Suárez C, Gude-Sampedro F. 2014. OptimalCutpoints: an R package for selecting optimal cutpoints in diagnostic tests. *J. Stat. Softw.* 61(8):1–36 (criterion `MaxSpSe`; package source 1.1-5 used). https://doi.org/10.18637/jss.v061.i08
8. Silverman BW. 1986. *Density Estimation for Statistics and Data Analysis.* Monographs on Statistics and Applied Probability, Chapman & Hall, London. (Kernel estimator eq. 2.2a, kernel normalisation eq. 2.2; rule-of-thumb bandwidth eq. 3.31.) https://ned.ipac.caltech.edu/level5/March02/Silverman/paper.pdf
9. R Core Team. `bw.nrd0` / `density` (stats package). Silverman's rule of thumb `0.9·min(sd, IQR/1.34)·n^(−1/5)`; `density()` default Gaussian kernel; `adjust` multiplies the bandwidth. https://stat.ethz.ch/R-manual/R-devel/library/stats/html/bandwidth.html , https://stat.ethz.ch/R-manual/R-devel/library/stats/html/density.html
