# ctDNA Analysis (Poisson Detection, Tumour Fraction, Mean VAF)

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology |
| Test Unit ID | ONCO-CTDNA-001 |
| Related Projects | Seqeron.Genomics.Oncology |
| Implementation Status | Production |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Circulating tumour DNA (ctDNA) analysis quantifies tumour-derived cell-free DNA (cfDNA) in plasma. This unit provides the well-defined quantitative pieces of ctDNA analysis: (a) the probability of *detecting* a variant in plasma under a Poisson sampling model given the number of input molecules and the mutant allele fraction [1][2]; (b) the limit-of-detection decision built on that model and the validated assay range [3]; (c) estimation of the ctDNA *tumour fraction* from clonal heterozygous SNV allele frequencies (tumour fraction = 2 · VAF) [4]; (d) the mean variant-allele-fraction summarization across reporters [3]; and (e) conversion of a cfDNA input mass to the haploid genome equivalents that parameterize the detection model [5][6]. The detection model is probabilistic; the tumour-fraction and mean-VAF computations are exact.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

cfDNA in plasma is a mixture of normal-derived and tumour-derived fragments. Only a small fraction is tumour-derived (median ~0.1% pre-treatment, ranging ~0.02%–3.2% by SNV/indel reporters in NSCLC) [3]. Whether a given tumour mutation is observed in plasma is governed by how many tumour molecules carrying it are actually sampled and sequenced — a counting problem in the low-burden regime [2].

### 2.2 Core Model

**Poisson detection.** With *n* sequenced haploid genome equivalents, mutant allele fraction *d*, and *k* independent tumour reporters, the number of mutant molecules sampled follows a Poisson distribution with mean λ = n·d (per reporter); the probability of observing at least one mutant molecule is [2]:

```
single reporter:  x = 1 − e^(−n·d)
k reporters:       p = 1 − e^(−n·d·k)
```

In the low-burden regime (λ < 3) detection is Poisson-limited: small changes in input or recovery shift results across the limit of detection [2].

**Panel test with sequencing errors** (Avanzini et al. 2020 [2]; reference program reiterlab/ctdna [8]). With T mutant tumour and N normal genome equivalents (cells) in the bloodstream there are n = 2(N + T) genomes and the tumour allele fraction is v = T/n. A fraction f = sample volume / blood volume · sequencing efficiency of them is sequenced with error rate e per base:

```
background position:          p₀ = f·e
position mutated in tumour:   p₁ = f·[(1 − v)·e + v·(1 − e)]
p-value of k fragments:       P(X ≥ k), X ~ Binomial(n, p₀)
position called:              fragments ≥ k*, with k* fixed or the smallest k whose p-value ≤ threshold
positive test (≥ r calls):    Σ_{i<r} P(C₁ = i)·P(C₀ ≥ r − i) + P(C₁ ≥ r)
```

C₁ and C₀ are the binomial numbers of called positions among the covered tumour mutations and the other panel positions. Specificity (no tumour) and sensitivity average this probability over the percentiles of the gamma-distributed plasma DNA concentration; for a tumour of M cells, T is Poisson with mean M·λ / (ε + b − d), ε = ln 2 / half-life, λ = d·q_d + q_n + b·q_b (apoptosis, necrosis, division; by default only q_d is not 0).

The p-value threshold for a requested false-positive rate α is the largest attainable p-value t with mean P(positive test without a tumour | t) ≤ α over the plasma DNA percentiles (α is divided by 365/interval for repeated tests). Benign lesions can add mutated positions with p₁ computed from their own allele fraction.

**Fragment sizes.** ctDNA fragments are shorter than other cfDNA, with the largest enrichment at 90–150 bp [9]. From supplied fragment lengths the library computes the features of [9], with P(a–b) the share of all fragments of a to b bp, ends included: P(20–150), P(100–150), P(160–180), P(180–220), P(250–320), the ratios P(20–150)/P(160–180), P(100–150)/P(163–169), P(20–150)/P(180–220), and the amplitude of the 10 bp oscillation. The amplitude is the sum of the heights (shares) at the peaks 81, 92, 102, 112, 122, 134, 144 bp minus the sum at the valleys 84, 96, 106, 116, 126, 137, 148 bp; a peak is the largest value within ±2 bp [10]. The short/long ratio of DELFI is 100–150 over 151–220 bp [11]; the paper takes it per 5 Mb window after a GC correction, the library over the lengths it is given.

**Mass → genome equivalents.** One haploid human genome = 3.3 pg of DNA [5]; therefore genome equivalents = mass(ng) · 1000 / 3.3 (≈ 303 GE per ng) [6].

**Tumour fraction.** For a clonal heterozygous somatic SNV at a copy-neutral diploid locus the expected VAF is v = π/2 (the m = 1, n_tot = 2 case of the CNAqc expected-VAF relation v = m·π / [2(1−π) + π·n_tot]) [4], so the tumour-derived fraction = 2·v. For any known multiplicity m and tumour total copy number n the relation inverts to

```
π = 2·v / (m + 2·v − n·v)
```

(`purity_estimation_fun` in the CNAqc source). π is the fraction of tumour *genomes* (cells) contributing to the cfDNA; the tumour share of the DNA *molecules* at the locus is π·n / (2(1−π) + π·n), which equals π only for n = 2.

**Mean VAF.** Per reporter VAF = alt reads / total reads; the ctDNA level is summarized as the mean fraction across reporters [3].

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Mutant molecules are sampled independently and rarely (Poisson regime) | At very high λ the Poisson and binomial agree, so no practical impact; at extreme over-dispersion the probability is mis-estimated |
| ASM-02 | Tumour-fraction loci are clonal, heterozygous, copy-neutral diploid | VAF no longer equals TF/2; tumour fraction estimate is biased (sub-clonal or CN-altered loci) |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Detection probability p = 1 − e^(−n·d·k) ∈ [0, 1] | exponential of a non-positive exponent ∈ (0,1]; 1 minus it ∈ [0,1) [2] |
| INV-02 | p = 0 ⇔ λ = n·d·k = 0 (n = 0 or d = 0) | 1 − e⁰ = 0 [2] |
| INV-03 | p is non-decreasing in n, d, k (strictly increasing while n>0, d>0) | λ is monotone in each factor; 1 − e^(−λ) is increasing in λ [2] |
| INV-04 | tumour fraction = 2 · mean VAF ∈ [0, 1] | v = π/2 ⇒ TF = 2v [4]; every per-variant VAF ≤ 0.5 ⇒ mean ≤ 0.5 ⇒ TF ≤ 1 |
| INV-05 | genome equivalents are linear in mass: GE(x ng) = x·1000/3.3, GE(0) = 0 | constant pg/genome conversion [5] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `genomeEquivalents` | `int` | required | Sequenced haploid genome equivalents n | ≥ 0 |
| `mutantAlleleFraction` | `double` | required | Mutant allele fraction d | finite, ∈ [0, 1] |
| `reporterCount` | `int` | 1 | Independent tumour reporters k | ≥ 1 |
| `minDetectionProbability` | `double` | 0.95 | Threshold p to call detected (`IsCtDnaDetected`) | ∈ (0, 1] |
| `requireExpectedMolecule` | `bool` | `false` | Extra caller rule λ ≥ 1 (`IsCtDnaDetected`); not part of the model | — |
| `variants` (copy-number form) | `IEnumerable<PurityVariant>` | required | Plasma VAF, multiplicity m, tumour total copy number n (normal copy number, default 2) | m ≤ n; implied π ≤ 1 |
| `variants` | `IEnumerable<VariantObservation>` | required | Plasma reporters (tumour read counts used) | non-null, non-empty |
| `cfDnaNanograms` | `double` | required | cfDNA input mass | finite, ≥ 0 |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `CtDnaDetectionProbability` | `double` | p = 1 − e^(−n·d·k) ∈ [0, 1] |
| `ExpectedMutantMolecules` | `double` | λ = n·d·k |
| `IsCtDnaDetected` | `bool` | p ≥ threshold (and λ ≥ 1 only with `requireExpectedMolecule`) |
| `CalculateTumorFraction` | `double` | 2 · mean clonal het VAF ∈ [0, 1] |
| `CalculateTumorFractionFromCopyNumber` | `double` | mean of 2v / (m + 2v − n·v) ∈ [0, 1] |
| `CalculateMeanVaf` | `double` | mean of alt/total across reporters ∈ [0, 1] |
| `HaploidGenomeEquivalents` | `double` | ng · 1000 / 3.3 |
| `CalculateCtDnaMutationPValue` | `double` | P(X ≥ k) under sequencing errors |
| `CalculateCtDnaPanelDetection` | `CtDnaPanelDetection` | probability of a positive panel test; fragments required per call |
| `CalculateCtDnaSpecificity`, `CalculateCtDnaSensitivity`, `CalculateCtDnaSensitivityForGenomeEquivalents` | `double` | averages over the plasma DNA (and Poisson tumour) percentiles |
| `CalculateCtDnaPValueThreshold` | `double` | calling threshold in (0, 1] for a requested false-positive rate |
| `ExpectedCirculatingTumorGenomes` | `double` | M·(d·q_d + q_n + b·q_b) / (ε + b − d) |
| `CalculatePositivePredictiveValue`, `CalculateNegativePredictiveValue` | `double` | PPV / NPV at a given prevalence; NaN when 0/0 |

### 3.3 Preconditions and Validation

`genomeEquivalents` < 0, `mutantAlleleFraction` ∉ [0,1] or NaN, `reporterCount` < 1, and `minDetectionProbability` ∉ (0,1] throw `ArgumentOutOfRangeException`. Null variant collections throw `ArgumentNullException`; empty collections throw `ArgumentException` (the statistic is undefined). A per-variant VAF > 0.5 in `CalculateTumorFraction` throws `ArgumentOutOfRangeException` (impossible for a diploid heterozygous SNV). `cfDnaNanograms` negative or non-finite throws `ArgumentOutOfRangeException`. Read-count validation (alt ≤ total, non-negative) is delegated to the shared VAF helper.

## 4. Algorithm

### 4.1 High-Level Steps

1. Compute λ = n·d·k.
2. Detection probability: p = 1 − e^(−λ).
3. Detection decision: detected ⇔ p ≥ threshold.
4. Tumour fraction: mean of per-variant VAFs (each ≤ 0.5), multiply by 2 (result ∈ [0,1] by construction).
5. Mean VAF: arithmetic mean of per-variant VAFs.
6. Genome equivalents: ng · 1000 / 3.3.

### 4.2 Decision Rules, Scoring, Reference Tables

| Constant | Value | Source |
|----------|-------|--------|
| pg per haploid genome | 3.3 | Devonshire et al. 2014 [5] |
| genome equivalents per ng | ≈ 303 (1000/3.3) | Alcaide et al. 2020 [6] |
| tumour fraction factor | 2 (TF = 2·VAF) | Antonello et al. 2024 [4] |
| optional λ floor (`requireExpectedMolecule`) | 1 | caller rule, not in the model |
| default detection probability | 0.95 | 95% sensitivity convention; Newman 2014 [3] |

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| Detection probability / λ / GE | O(1) | O(1) | scalar arithmetic |
| Tumour fraction (both forms) / mean VAF | O(n) | O(1) | single pass over n reporters; matches Registry O(n) |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [OncologyAnalyzer.CtdnaMrdChip.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (constants in `OncologyAnalyzer.cs`)

- `OncologyAnalyzer.CtDnaDetectionProbability(int, double, int)`: p = 1 − e^(−n·d·k).
- `OncologyAnalyzer.ExpectedMutantMolecules(int, double, int)`: λ = n·d·k.
- `OncologyAnalyzer.IsCtDnaDetected(int, double, int, double, bool)`: p ≥ threshold, optional λ ≥ 1 rule.
- `OncologyAnalyzer.CalculateTumorFraction(IEnumerable<VariantObservation>)`: 2 · mean clonal het VAF.
- `OncologyAnalyzer.CalculateTumorFractionFromCopyNumber(IEnumerable<PurityVariant>)`: mean of the per-variant inversion used by `EstimatePurity` (which reports the median).
- `OncologyAnalyzer.CalculateMeanVaf(IEnumerable<VariantObservation>)`: mean of alt/total.
- `OncologyAnalyzer.HaploidGenomeEquivalents(double)`: ng → GE.
- Fragment sizes: [OncologyAnalyzer.CtdnaFragmentSizes.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaFragmentSizes.cs): `CtDnaFragmentSizeDistribution`, `CalculateCtDnaFragmentSizeFeatures`, and `CharacterizeInvarFragmentSizes` (counts by length per sample and per case/control group, as in INVAR2 `sizeCharacterisation.R`).
- Sequencing-error model: [OncologyAnalyzer.CtdnaSequencingErrorModel.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaSequencingErrorModel.cs); parameters in `CtDnaAssayModel` and `CtDnaSheddingModel` (defaults of the reference program), call rule `CtDnaMutationCallRule`. Quantiles are in `StatisticsHelper.Quantiles.cs`.

### 5.2 Current Behavior

`CtDnaDetectionProbability` obtains λ from `ExpectedMutantMolecules` (single validation path) and evaluates 1 − e^(−λ) through the private `PoissonProbabilityAtLeastOne` helper, which uses Kahan's cancellation-free expm1 identity (1 − u)·λ/(−ln u), u = e^(−λ), for λ ≤ ln 2 and the direct 1 − u for λ > ln 2; it matches `-numpy.expm1(-λ)` to the last bit, whereas the naive `1 − Math.Exp(−λ)` lost relative precision for small λ (2.2·10⁻⁵ relative error at λ = 10⁻¹²; exactly 0 for λ < 1.1·10⁻¹⁶). `IsCtDnaDetected` uses the same helper (review 2026-09). `CalculateTumorFraction` and `CalculateMeanVaf` share one private mean helper (`MeanReporterVaf`) over the existing `CalculateVaf` (so read-count validation is shared with the somatic-calling methods); a reporter with zero coverage contributes VAF 0 (convention of `CalculateVaf`). Per-variant VAF > 0.5 is rejected before averaging, so TF = 2·mean ≤ 1 without a clamp. This unit involves no substring search/matching, so the repository suffix tree is not applicable.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Poisson detection probability p = 1 − e^(−n·d·k) and mean λ = n·d·k [2].
- Mass→genome-equivalents conversion at 3.3 pg/haploid genome [5][6].
- Tumour fraction = 2 · VAF for clonal heterozygous copy-neutral diploid SNVs [4].
- Mean variant allele fraction across reporters [3].

- Fragment-size features [9][10], DELFI short/long ratio [11] and the INVAR2 size tables. Choices the sources leave open: range ends are included; a tie within ±2 bp gives no peak.
- Sequencing-error panel model: detection probability, specificity, sensitivity, p-value threshold for a false-positive rate, PPV, NPV [2][8].

**Differences from the reference program [8]:**

- For a p-value threshold below its internal fragment cap (about 1e-13), `calculate_detection_probability` falls back to one required fragment and reports a detection probability near 1. This library uses the true critical value (11 fragments at 1e-20 in the tested case).
- `compute_pval_th` caps the fragment count by the sequencing error rate. With strongly shedding benign lesions the cap is too low and it returns its largest p-value; in the tested case the false-positive rate becomes 1 instead of 0.01. This library extends the count until the threshold is exact, and throws `InvalidOperationException` when no representable threshold meets the limit.
- `calculate_specificity` and `calculate_sensitivity` fail in the reference when a fixed fragment count is given (a log line formats a missing p-value); here both rules work.
- `simulate_pval_th`, an unseeded Monte Carlo version of the analytical threshold, is not provided.

**Licence note:** reiterlab/ctdna is GPL-3.0. The C# was written after reading that code; no code is stored here.

**Intentionally simplified:**

- Detection decision: the literature gives the probability but no single universal "called detected" threshold; the boolean `IsCtDnaDetected` adds a caller-supplied probability threshold (default 0.95). Until review 2026-09 it also required λ ≥ 1; that floor contradicted the model (λ = 0.5 still gives p = 0.39) and is now opt-in. The default threshold is unaffected, because p ≥ 0.95 already needs λ ≥ 2.996. **Consequence:** the boolean (not the probability) depends on the 0.95 default; callers needing a different operating point pass their own threshold.

**Not implemented:**

- Reading fragment lengths from a BAM file (no BAM reader is used here; the caller supplies the lengths), and the trained cancer classifiers of the fragment-size studies (not published).
- CHIP-background filtering and matched-tumour VCF cross-referencing — covered by separate units (ONCO-CHIP-001). **Users should rely on:** those units.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| n = 0 or d = 0 | p = 0; not detected | λ = 0 ⇒ 1 − e⁰ = 0 [2] |
| Sub-molecule input (λ < 1) | decided by p alone (λ = 0.5 ⇒ p = 0.3935) | λ is an expectation, not a count [2] |
| VAF below assay LoD (~0.025%) | low p; typically not detected | validated detection range starts at 0.025% [3] |
| Mean VAF > 0.5 in tumour-fraction | per-variant VAF > 0.5 throws | impossible for diploid het SNV [4] |
| Empty / null variant set | `ArgumentException` / `ArgumentNullException` | statistic undefined |

### 6.2 Limitations

`CtDnaDetectionProbability` assumes independent Poisson sampling without sequencing errors; use the panel model when errors matter. Neither models PCR duplication or strand-specific recovery; UMI error suppression enters only through a lower error rate. In the panel model the tumour mutations are clonal, on one of two copies, and all positions share one error rate. Tumour-fraction estimation assumes clonal mutations; `CalculateTumorFraction` also assumes heterozygous copy-neutral diploid loci (use the copy-number form elsewhere). Sub-clonal variants bias both. Fragment-size features are descriptive; no cancer call is derived from them.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
// n = 15,000 genome equivalents (~50 ng cfDNA), d = 0.001 (0.1% VAF), 1 reporter ⇒ λ = 15.
double p = OncologyAnalyzer.CtDnaDetectionProbability(15000, 0.001, 1); // 0.99999969...
bool detected = OncologyAnalyzer.IsCtDnaDetected(15000, 0.001);          // true

// Tumour fraction from two clonal het SNVs at VAF 0.10 and 0.20:
var variants = new[]
{
    new OncologyAnalyzer.VariantObservation("1", 100, "A", "T", 10, 100, 0, 100),
    new OncologyAnalyzer.VariantObservation("1", 200, "C", "G", 20, 100, 0, 100),
};
double tf = OncologyAnalyzer.CalculateTumorFraction(variants); // 2 * 0.15 = 0.30
```

**Numerical walk-through:** n·d = 15,000 × 0.001 = 15 expected mutant molecules (cf. Pessoa 2023) [7]; p = 1 − e^(−15) = 0.99999969409…

### 7.3 Related Tests, Evidence, or Documents

- Tests: [OncologyAnalyzer_CtDnaAnalysis_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_CtDnaAnalysis_Tests.cs) — covers `INV-01`..`INV-05`
- Evidence: [ONCO-CTDNA-001-Evidence.md](../../../docs/Evidence/ONCO-CTDNA-001-Evidence.md)
- TestSpec: [ONCO-CTDNA-001.md](../../../tests/TestSpecs/ONCO-CTDNA-001.md)
- Related algorithms: [Clonal_Subclonal_Classification](Clonal_Subclonal_Classification.md)

## 8. References

1. Newman A.M., Bratman S.V., To J., et al. 2014. An ultrasensitive method for quantitating circulating tumor DNA with broad patient coverage (CAPP-Seq). Nature Medicine 20(5):548–554. https://doi.org/10.1038/nm.3519
2. Avanzini S., Kurtz D.M., Chabon J.J., et al. 2020. A mathematical model of ctDNA shedding predicts tumor detection size. Science Advances 6(50):eabc4308. https://doi.org/10.1126/sciadv.abc4308 (shedding model and panel test, full text PMC7732186; the closed form 1 − e^(−n·d·k) is from US Patent 11,085,084 B2, https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/11085084)
3. Newman et al. 2014, CAPP-Seq full text. https://pmc.ncbi.nlm.nih.gov/articles/PMC4016134/
4. Antonello A., et al. 2024. CNAqc: quality control for cancer copy-number and purity. Genome Biology 25:38. https://doi.org/10.1186/s13059-024-03170-5
5. Devonshire A.S., Whale A.S., Gutteridge A., et al. 2014. Towards standardisation of cell-free DNA measurement in plasma. Anal Bioanal Chem. https://pmc.ncbi.nlm.nih.gov/articles/PMC4182654/
6. Alcaide M., Cheung M., Hillman J., et al. 2020. Evaluating the quantity, quality and size distribution of cell-free DNA by multiplex droplet digital PCR. Scientific Reports 10:12564. https://doi.org/10.1038/s41598-020-69432-x
7. Pessoa L.S., et al. 2023. Genomic approaches to cancer and minimal residual disease detection using circulating tumor DNA. https://pmc.ncbi.nlm.nih.gov/articles/PMC10314661/
8. Reiter J.G., Avanzini S. ctdna 0.1.2 (commit a23aa0ca). https://github.com/reiterlab/ctdna
9. Mouliere F., et al. 2018. Enhanced detection of circulating tumor DNA by fragment size analysis. Science Translational Medicine 10(466):eaat4921. https://pmc.ncbi.nlm.nih.gov/articles/PMC6483061/
10. Mouliere F., et al. 2018. Detection of cell-free DNA fragmentation and copy number alterations in cerebrospinal fluid from glioma patients. EMBO Molecular Medicine 10(12):e9323. https://pmc.ncbi.nlm.nih.gov/articles/PMC6284385/
11. Cristiano S., et al. 2019. Genome-wide cell-free DNA fragmentation in patients with cancer. Nature 570:385-389 (full text PMC6774252; same bounds in finaletoolkit 1.1.0 `_delfi.py`).
