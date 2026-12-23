# Somatic Mutation Calling

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology |
| Test Unit ID | ONCO-SOMATIC-001 |
| Related Projects | Seqeron.Genomics.Oncology |
| Implementation Status | Implemented (VAF-threshold rule + Strelka somatic SNV model (Saunders 2012) + Mutect2 somatic likelihoods model, biallelic pileup form with uniform or per-read qualities) |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Somatic mutation calling classifies each tumor variant as **somatic** (acquired by the tumor) or **germline** (inherited) by comparing the variant's allele frequency in the tumor against its allele frequency in a matched normal sample. A variant is somatic when it is present in the tumor and absent in the matched normal [1][3]. Three classifiers are provided: a deterministic VAF-threshold rule that realizes the somatic-state criterion of established callers (§2–§4), the GATK Mutect2 somatic likelihoods model (TLOD, NLOD, allele fraction; §5.5), and Strelka's joint tumor/normal allele-frequency SNV model (QSS, QSS_NT, NT; §5.6).

## 2. Scientific / Formal Basis

### 2.1 Domain Context

A tumor genome carries both inherited germline variants and acquired somatic mutations. To isolate the somatic mutations that drive or mark the cancer, a matched normal sample (e.g. blood) from the same patient is sequenced alongside the tumor. Variants seen in both samples are germline; variants seen only in the tumor are somatic [1][3].

### 2.2 Core Model

For a variant at one site, the variant allele frequency (VAF) in a sample is `f = altReads / totalReads` (continuous allele frequency) [2]. Strelka defines the somatic state as **S = {(f_t, f_n): f_t ≠ f_n}** — the tumor allele frequency `f_t` differs from the normal allele frequency `f_n` — and restricts reported calls to a **homozygous-reference normal genotype** P(S, G_n = ref/ref | D) [1]. Mutect2 states that with no matched normal the normal likelihood ℓ_n = 1, and given a matched normal it skips variants clearly present in the germline [3].

The rule-based realization: a variant is **Somatic** when `f_t ≥ τ_t` (present in tumor) and `f_n ≤ τ_n` (absent / ref-ref in normal); **Germline** when `f_t ≥ τ_t` and `f_n > τ_n`; **NotDetected** when `f_t < τ_t`. The tumor detection threshold τ_t = 0.05 follows the whole-exome VAF limit of detection (calls ≤ 5% VAF are frequently sequencing errors) [4]; the normal absence ceiling τ_n = 0.01 is the configurable sub-percent noise band consistent with the ref/ref restriction [1][4].

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Normal at homozygous reference is captured by a fixed VAF ceiling τ_n (default 1%) | If τ_n too high, true somatic calls with low normal contamination are kept; if too low, CHIP/contamination escapes as somatic |
| ASM-02 | Somatic confidence is the monotone allele-frequency separation max(0, f_t − f_n) | Not a calibrated probability; cannot be compared to caller LOD/QSS scores |

ASM-01 and ASM-02 belong to the VAF rule only; §5.6 computes the Strelka posterior.

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Somatic ⇔ f_t ≥ τ_t ∧ f_n ≤ τ_n | direct from the decision rule [1][4] |
| INV-02 | f_t < τ_t ⇒ NotDetected | LoD gate applied first [4] |
| INV-03 | 0 ≤ SomaticScore ≤ 1, = max(0, f_t − f_n) | both VAFs ∈ [0,1] (ASM-02) |
| INV-04 | FilterGermlineVariants returns exactly the Somatic subset | filter is defined as Status == Somatic [3] |
| INV-05 | totalReads = 0 ⇒ VAF = 0 | uncovered site treated as allele-absent [2] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| variants | `IEnumerable<VariantObservation>` | required | tumor variants with matched-normal read evidence | non-null |
| tumorVafThreshold | `double` | 0.05 | τ_t, min tumor VAF for presence | [0, 1] |
| normalVafThreshold | `double` | 0.01 | τ_n, max normal VAF for absence | [0, 1] |
| VariantObservation.TumorAltReads / TumorTotalReads | `int` | required | tumor alt and total read counts | 0 ≤ alt ≤ total |
| VariantObservation.NormalAltReads / NormalTotalReads | `int` | required | normal alt and total read counts | 0 ≤ alt ≤ total |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| SomaticCall.TumorVaf | `double` | f_t = tumorAlt / tumorTotal |
| SomaticCall.NormalVaf | `double` | f_n = normalAlt / normalTotal (0 if uncovered) |
| SomaticCall.Status | `SomaticStatus` | Somatic / Germline / NotDetected |
| SomaticCall.SomaticScore | `double` | max(0, f_t − f_n) when Somatic, else 0 |

### 3.3 Preconditions and Validation

`variants` must be non-null (`ArgumentNullException`). Thresholds must be in [0, 1] (`ArgumentOutOfRangeException`). Read counts must be non-negative and `alt ≤ total` (`ArgumentOutOfRangeException`). Positions are 1-based. `totalReads = 0` yields VAF 0 (tumor-only / uncovered normal). Output preserves input order and count.

## 4. Algorithm

### 4.1 High-Level Steps

1. Validate inputs and thresholds.
2. For each variant compute `f_t = tumorAlt/tumorTotal` and `f_n = normalAlt/normalTotal` (0 if total = 0).
3. If `f_t < τ_t` → NotDetected.
4. Else if `f_n ≤ τ_n` → Somatic; else → Germline.
5. Somatic score = `max(0, f_t − f_n)` for somatic calls (0 otherwise).

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

| Condition | Status |
|-----------|--------|
| f_t < τ_t | NotDetected |
| f_t ≥ τ_t ∧ f_n ≤ τ_n | Somatic |
| f_t ≥ τ_t ∧ f_n > τ_n | Germline |

τ_t = 0.05 [4]; τ_n = 0.01 [1][4]; diploid heterozygous fraction reference 1/2 noted by FilterMutectCalls [3].

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| CallSomaticMutations | O(n) | O(n) | n = variants; one pass, output list |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [OncologyAnalyzer.SomaticCalling.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.SomaticCalling.cs)

- `OncologyAnalyzer.CallSomaticMutations(variants, τ_t, τ_n)`: classifies every variant.
- `OncologyAnalyzer.Classify(variant, τ_t, τ_n)`: single-variant classification.
- `OncologyAnalyzer.FilterGermlineVariants(variants, τ_t, τ_n)`: returns the somatic subset.
- `OncologyAnalyzer.CalculateSomaticScore(variant)`: separation score in [0, 1].
- `OncologyAnalyzer.CallStrelkaSomaticSnv(site, options)`: Strelka somatic SNV model from per-read bases, qualities and strands (§5.6).
- `OncologyAnalyzer.CallStrelkaSomaticSnv(variant, baseQuality, options)`: the same from read counts.
- `OncologyAnalyzer.CallSomaticMutationsMutect2(variants, baseQuality, hasMatchedNormal, τ_TLOD = 3.0, τ_NLOD = 2.2)`: Mutect2 somatic likelihoods model (§5.5).
- `OncologyAnalyzer.CallSomaticMutationsMutect2(sites, τ_TLOD, τ_NLOD, baseQualityScoreThreshold = 18)`: the same model from per-read qualities (`Mutect2ReadEvidence`, `Mutect2Pileup`, `Mutect2Read`).
- `OncologyAnalyzer.CalculateMutect2TumorLog10Odds` / `CalculateMutect2NormalLog10Odds` / `CalculateMutect2AlleleFraction`: TLOD / NLOD / allele fraction, from `(ref, alt, Q)` or from a `Mutect2Pileup`.

### 5.2 Current Behavior

Pure in-memory classification on `VariantObservation` records (no VCF parsing in this unit). This is not a search/matching operation, so the repository suffix tree is not applicable (no substring search, pattern matching, or occurrence enumeration is involved).

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Somatic ⇔ present in tumor and absent in matched normal, with normal at ref/ref [1][3].
- VAF = altReads/totalReads continuous allele frequency [2].
- Tumor 5% VAF limit of detection gate [4].
- Tumor-only mode handled (no normal coverage ⇒ f_n = 0, ℓ_n = 1 analogue) [3].

**The VAF rule versus the published model:** the rule of §4 uses a fixed normal ceiling τ_n and the separation score
max(0, f_t − f_n); neither is a probability. It is kept unchanged for backward compatibility. The probabilistic
Strelka model of the same source is `CallStrelkaSomaticSnv` (§5.6).

**Implemented since 2026-09 (see §5.5):** the Mutect2 somatic likelihoods model (TLOD / NLOD, emission logic, posterior allele fraction) on read counts or per-read qualities; the Strelka somatic SNV model (QSS / QSS_NT / NT, §5.6).

**Not implemented:**

- Strelka indel model, read realignment and post-call filters / empirical scoring; Mutect2 local assembly, Pair-HMM over full haplotypes, fragment merging, FilterMutectCalls filters; panel-of-normals and germline-resource priors, LOH/copy-number correction; **users should rely on:** GATK Mutect2 / Strelka2 for production probabilistic calling.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | τ_n fixed normal ceiling | Assumption | borderline contamination classification | accepted | ASM-01; configurable parameter |
| 2 | Separation score | Assumption | not a calibrated probability | accepted | ASM-02 |

### 5.5 Mutect2 somatic likelihoods model (2026-09)

Source: GATK `docs/mutect/mutect.tex` §"Somatic Likelihoods Model" and the GATK source
(`SomaticLikelihoodsEngine.logEvidence`, `SomaticGenotypingEngine.somaticLogOdds` / `diploidAltLogOdds`,
`M2ArgumentCollection`, `PairHMM`, `AlleleLikelihoods.normalizeLikelihoods`).

- Read likelihoods at base quality Q (ε = 10^(−Q/10)): matching allele 1−ε, mismatching ε/3 (Pair-HMM tri-state
  correction 3.0); each read's worse likelihood floored at best·10^(−4.5) (global mismapping rate Q45).
- Model evidence (mean-field Dirichlet, flat prior α = (1,1)): iterate β = α + Σ_r z̄_r, z̄_ra ∝ exp(ψ(β_a) − ψ(Σβ))·ℓ_ra,
  from β = (1,1) until ‖Δβ‖₁/Σβ < 0.001; ln P(R|A) = g(α) − g(β) + Σ_r Σ_a z̄_ra (ln ℓ_ra − ln z̄_ra), g(ω) = lnΓ(Σω) − Σ lnΓ(ω_a).
- TLOD = [ln P(R|{ref,alt}) − ln P(R|{ref})]/ln 10; NLOD = [Σ ln ℓ_ref − Σ (ln(ℓ_ref+ℓ_alt) + ln ½)]/ln 10.
- Emit when TLOD > 3.0 (`--tumor-lod-to-emit`); with a matched normal, Somatic iff NLOD > 2.2 (`--normal-lod`), else skipped as Germline; tumor-only skips the NLOD test (ℓ_n = 1).
- Quality preprocessing (`PairHMMLikelihoodCalculationEngine.capMinimumReadQualities`): each base quality is capped by
  the read's mapping quality, then replaced by 6 (`QualityUtils.MIN_USABLE_Q_SCORE`) when below 18
  (`--base-quality-score-threshold`).
- Allele fraction (`SomaticGenotypingEngine.addGenotypes`, VCF `FORMAT/AF`): β = `alleleFractionsPosterior` with flat
  prior (1, 1), AF = β_alt/(β_ref+β_alt); exposed per sample as `Mutect2SomaticCall.TumorAlleleFraction` /
  `NormalAlleleFraction` (NaN without a normal; 0.5, the prior mean, for an empty pileup). GATK writes it only for
  emitted alleles; here it is computed for every input. It is not the empirical VAF (`TumorVaf`).
- Count form: all reads share one base quality and ref = total − alt. Per-read form: each `Mutect2Read` carries its
  base quality and optional mapping quality; reads with a third base can be passed as `OtherReads` (ε/3 under both
  alleles, as in GATK's matrix). One entry is one fragment. In both forms the likelihood is that of the variant base
  under the ungapped alignment. Cross-checked against a per-read Python port of the GATK code (agreement < 1e-8) and
  against the exact flat-prior marginal likelihood (e.g. 75 ref/25 alt Q30: 61.5425 vs exact 61.5429).

| Pileup (ref/alt, Q) | TLOD | Pileup (ref/alt, Q) | NLOD |
|---|---|---|---|
| 75/25, Q30 | 61.5425 | 100/0, Q30 | 30.0885 |
| 98/2, Q30 | 1.2661 | 97/3, Q30 | 19.6585 |
| 97/3, Q30 | 3.2296 | 7/0, Q30 | 2.1062 |
| 97/3, Q20 | 0.3264 | 8/0, Q30 | 2.4071 |

Allele fraction at Q30: 75/25 → 0.2547 (VAF 0.25); 97/3 → 0.0390 (VAF 0.03); 100/0 → 0.0098. Per-read example (ref
30×Q37, 30×Q30, 15×Q22; alt 12×Q35, 6×Q20, 3×Q41): TLOD 53.2183, AF 0.2238 (VAF 0.2188).

### 5.6 Strelka somatic SNV model (Saunders et al. 2012)

Sources: [1] §2.3 (joint allele-frequency posterior, prior, practical computation) and the original Strelka
strand-grid SNV caller (`position_somatic_snv_strand_grid.cpp`, Illumina/strelka commit f5d2dc0a, 2012), which
fixes what the paper leaves to its images and supplement. Original code of this unit; no Strelka code is copied.

- **States.** f ∈ {4 homozygous alleles} ∪ {6 allele pairs × 0.1 … 0.9} (11 points per axis, at most two non-zero
  frequencies): 58 states. Plus 12 single-strand noise states (reference + one allele at 0.1 … 0.4 on one strand).
- **Likelihood.** L(f) = Π_b Σ_a f_a·P(b|a), P(b|a) = 1−e if b = a else e/3, e = 10^(−Q/10). A strand state uses f on
  one strand and pure reference on the other, averaged over the two strands.
- **Normal prior.** π(f_n) = (1−μ)·P_diploid for the 10 diploid states; μ(1−σ)·[P(het) + (P(hom₁)+P(hom₂))/3]/8 for
  the 8 other frequencies of each axis; μσ·P(ref/ref)/3/8 for each strand state. P_diploid from θ (ref reference R):
  het with R θ/3, het without R θ²/3, non-reference hom θ/6, ref/ref the remainder.
- **Joint prior.** π(f_n)(1−γ) for f_t = f_n; π(f_n)·γ/57 for f_t ≠ f_n; γ = P(S).
- **Outputs.** QSS = round(−10 log10 P(f_t = f_n | D)). NT = argmax of the single-sample normal posterior over the 58
  states, with the caller's polymorphic-site genotype prior (ref/ref (1−θ)/4, het with R (1−θ)/6, het without R θ/3,
  other hom (1−θ)/12, same noise terms); any non-homozygous frequency is `Heterozygous`. QSS_NT =
  round(−10 log10(1 − P(S|D)·P(G_n|D_n))), 0 when QSS = 0. With tier-2 reads, QSS = min over tiers, QSS_NT = the lower
  one, and differing NT gives `Conflict` (QSS_NT = 0). `IsSomatic` = NT ref/ref and QSS_NT ≥ 15.

| Parameter | Default | Source |
|---|---|---|
| γ = P(S) | 1e-6 | [1]; `somatic_snv_rate` |
| μ (noise) | 5e-7 | [1] (the 2012 binary's built-in default is 5e-6; the paper value is used) |
| σ (strand fraction of noise) | 0.5 | [1]; `shared_site_error_strand_bias_fraction` |
| θ | 0.001 | [1]; `bsnp_diploid_theta` |
| minimum QSS_NT | 15 | [1] §3.1; workflow `ssnvQuality_LowerBound` |

| Tumor ref/alt | Normal ref/alt (Q30) | QSS / QSS_NT / NT |
|---|---|---|
| 75/25 | 100/0 | 88 / 88 / ref |
| 95/5 | 100/0 | 5 / 5 / ref |
| 50/50 | 50/50 | 0 / 0 / het |
| 60/0 | 30/30 | 80 / 74 / het (loss of heterozygosity) |

A strand-less input (the count overload, or any read with `IsForwardStrand = null`) omits the 12 strand states, which
equals σ = 0 with μ(1−σ) unchanged. Reads must already be filtered (tier filters, mapping quality, mismatch density are
upstream). The 2012 model has no term for tumor cells contaminating the normal and no indel model here; later Strelka
releases add contamination tolerance and empirical scoring, which this method does not include.

Verification: identical QSS, QSS_NT and NT to the original 2012 C++ functions and to an independent Python
transcription on 3000 random pileups (depth 0–120, Q 2–40, both strands, four parameter sets); probabilities agree
with the Python transcription within 2e-13.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Tumor-only (normal total = 0) | f_n = 0 ⇒ Somatic if f_t ≥ τ_t | ℓ_n = 1 with no matched normal [3] |
| Sub-5% tumor VAF | NotDetected | WES LoD [4] |
| Normal VAF just above τ_n (CHIP) | Germline | present in normal [3] |
| f_n ≥ f_t | score = 0 | no somatic separation (INV-03) |
| Empty input | empty result | trivial |

### 6.2 Limitations

The rule of §4 is a single-site allele-fraction rule with deterministic cutoffs, not calibrated posteriors. Neither it nor the biallelic Mutect2 form does haplotype modeling, and neither has an indel error model, copy-number / LOH correction, panel-of-normals or read-level artifact filtering. The Strelka model (§5.6) is the 2012 count-level SNV posterior on pre-filtered reads, without indels, contamination tolerance or post-call filters. None is a substitute for a full somatic caller.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
var variants = new[]
{
    new OncologyAnalyzer.VariantObservation("chr1", 100, "A", "T", 25, 100, 0, 100),  // Somatic
    new OncologyAnalyzer.VariantObservation("chr1", 200, "C", "G", 48, 100, 50, 100), // Germline
};
var calls = OncologyAnalyzer.CallSomaticMutations(variants);
// calls[0].Status == Somatic, calls[0].SomaticScore == 0.25
// calls[1].Status == Germline, calls[1].SomaticScore == 0.0
```

**Numerical walk-through:** Variant A: f_t = 25/100 = 0.25 ≥ 0.05 and f_n = 0/100 = 0.00 ≤ 0.01 → Somatic; score = 0.25 − 0.00 = 0.25. Variant B: f_t = 0.48 ≥ 0.05 but f_n = 0.50 > 0.01 → Germline; score 0.

### 7.3 Related Tests, Evidence, or Documents

- Tests: [OncologyAnalyzer_CallSomaticMutations_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_CallSomaticMutations_Tests.cs) — covers `INV-01`..`INV-05`
- Tests: [OncologyAnalyzer_CallStrelkaSomaticSnv_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_CallStrelkaSomaticSnv_Tests.cs) — §5.6
- Evidence: [ONCO-SOMATIC-001-Evidence.md](../../../docs/Evidence/ONCO-SOMATIC-001-Evidence.md)

## 8. References

1. Saunders CT, Wong WSW, Swamy S, Becq J, Murray LJ, Cheetham RK. 2012. Strelka: accurate somatic small-variant calling from sequenced tumor-normal sample pairs. Bioinformatics 28(14):1811–1817. https://doi.org/10.1093/bioinformatics/bts271
2. Kim S, Scheffler K, Halpern AL, et al. 2018. Strelka2: fast and accurate calling of germline and somatic variants. Nature Methods 15:591–594. https://doi.org/10.1038/s41592-018-0051-x
3. Benjamin D, et al. / Broad Institute. 2019. GATK Mutect2 model documentation (mutect.tex). https://raw.githubusercontent.com/broadinstitute/gatk/master/docs/mutect/mutect.tex
4. Yan YH, Chen SX, Cheng LY, et al. 2021. Confirming putative variants at ≤ 5% allele frequency using allele enrichment and Sanger sequencing. Scientific Reports 11:11640. https://doi.org/10.1038/s41598-021-91142-1
