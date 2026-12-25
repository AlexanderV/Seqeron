# Somatic Mutation Calling

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology |
| Test Unit ID | ONCO-SOMATIC-001 |
| Related Projects | Seqeron.Genomics.Oncology |
| Implementation Status | Implemented (VAF-threshold rule + Strelka somatic SNV and indel models (Saunders 2012) + Mutect2 somatic likelihoods model: biallelic pileup forms and read x allele likelihood-matrix form for multiallelic sites and indels) |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Somatic mutation calling classifies each tumor variant as **somatic** (acquired by the tumor) or **germline** (inherited) by comparing the variant's allele frequency in the tumor against its allele frequency in a matched normal sample. A variant is somatic when it is present in the tumor and absent in the matched normal [1][3]. Three classifiers are provided: a deterministic VAF-threshold rule that realizes the somatic-state criterion of established callers (§2–§4), the GATK Mutect2 somatic likelihoods model (TLOD, NLOD, allele fraction; §5.5), and Strelka's joint tumor/normal allele-frequency models for SNVs (QSS, QSS_NT, NT; §5.6) and indels (QSI, QSI_NT, NT; §5.7).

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
- `OncologyAnalyzer.CallStrelkaSomaticIndel(site, options)`: Strelka somatic indel model from per-read allele likelihoods (§5.7).
- `OncologyAnalyzer.CallSomaticVarScan(site, options)` / `CallSomaticMutationsVarScan(sites, options)`: VarScan 2 `somatic` comparison from filtered per-allele read counts (§5.8); `CalculateVarScanPValue` is its Fisher test.
- `OncologyAnalyzer.CallSomaticMutationsMutect2(variants, baseQuality, hasMatchedNormal, τ_TLOD = 3.0, τ_NLOD = 2.2)`: Mutect2 somatic likelihoods model (§5.5).
- `OncologyAnalyzer.CallSomaticMutationsMutect2(sites, τ_TLOD, τ_NLOD, baseQualityScoreThreshold = 18)`: the same model from per-read qualities (`Mutect2ReadEvidence`, `Mutect2Pileup`, `Mutect2Read`).
- `OncologyAnalyzer.CallSomaticMutationsMutect2(sites, τ_TLOD, τ_NLOD, minimumAlleleFraction = 0, globalReadMismappingRatePhred = 45)`: the same model on read x allele log-likelihood matrices (`Mutect2LikelihoodSite`), any number of alt alleles (§5.5).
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

**Implemented since 2026-09 (see §5.5):** the Mutect2 somatic likelihoods model (TLOD / NLOD, emission logic, posterior allele fraction) on read counts, per-read qualities or read x allele likelihood matrices (multiallelic sites, indels); the Strelka somatic SNV model (QSS / QSS_NT / NT, §5.6) and indel model (QSI / QSI_NT / NT, §5.7).

**Not implemented:**

- Read realignment and candidate-indel discovery; depth / filtered-basecall post-call filters and empirical scoring; Mutect2 local assembly, Pair-HMM over full haplotypes and their marginalization to alleles (the matrix form takes the result), merging of overlapping mates, FilterMutectCalls filters; panel-of-normals and germline-resource priors, LOH/copy-number correction; **users should rely on:** GATK Mutect2 / Strelka2 for production probabilistic calling.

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

**Read x allele likelihood matrix (multiallelic sites and indels).** `Mutect2LikelihoodSite` holds, per sample, one row
per read (or fragment) of natural-log likelihoods ln P(read | allele), column 0 the reference and column i alt i. This
is the matrix `SomaticGenotypingEngine.callMutations` works on after marginalizing haplotypes; the biallelic pileup
forms are the special case of rows (ln(1−ε), ln(ε/3)) and use the same code.

- Each row is floored at (row maximum) − Q/10·ln 10, Q = 45 (`--phred-scaled-global-read-mismapping-rate`; ≤ 0 disables).
- TLOD(a) = [ln P(R | all alleles) − ln P(R | all alleles except a)]/ln 10, pseudocount 1 for the reference and
  1 − ln 2/ln(minAF) for every alt (1 when `--minimum-allele-fraction` = 0). NALOD(a) is the same on the normal.
- NLOD(a) = hom-ref vs ref/a het in the normal, using only columns 0 and a (after the floor over all alleles).
- Per allele: NotDetected if TLOD ≤ τ_T; else Germline if there is a normal and NLOD ≤ τ_N; else Somatic.
  `Mutect2SiteCall.IsEmitted` is true when at least one allele is Somatic (GATK then lists every emitted allele,
  germline ones included).
- AF: flat-prior posterior mean over the reference and the emitted alts (`addGenotypes`). GATK reports nothing for a
  non-emitted allele; here it is computed over the reference, the emitted alts and that allele (equal to the biallelic
  forms' value when there is one alt).
- A sample without rows: TLOD/NLOD/NALOD 0, AF 1/(number of alleles in the set).
- Inputs: NaN and +∞ are rejected; −∞ is accepted only when the floor makes it finite.

The caller provides assembly, realignment / Pair-HMM, the per-allele likelihood (maximum over the haplotypes carrying
the allele), summing of overlapping mates into one row and read selection. A Pair-HMM log10 likelihood is multiplied by
ln 10. Cross-check: 1500 random sites (2–5 alleles, 3745 alt alleles, depths 0–149, tumor-only and matched, minAF 0 /
0.01 / 0.3, floor 45 / 20 / off) against the compiled GATK 4.6.1.0 classes (relative difference ≤ 1.8e-9, all statuses
equal) and an independent Python port of the Java source (≤ 1.6e-10).

| Site (reads per allele, Q30) | Alt | TLOD | NLOD | AF |
|---|---|---|---|---|
| tumor 60/25/15, normal 30/0/0 | 1 | 61.7838 | 9.0266 | 0.2523 |
| | 2 | 33.0209 | 9.0266 | 0.1552 |
| tumor 40/40/12/0, normal 15/15/0/0 | 1 (germline) | 111.0675 | −43.1237 | 0.4317 |
| | 2 (somatic) | 25.6128 | 4.5133 | 0.1367 |
| | 3 (not detected) | −1.5003 | 4.5133 | 0.0104 |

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
upstream). The 2012 model has no term for tumor cells contaminating the normal (indels: §5.7); later Strelka
releases add contamination tolerance and empirical scoring, which this method does not include.

Verification: identical QSS, QSS_NT and NT to the original 2012 C++ functions and to an independent Python
transcription on 3000 random pileups (depth 0–120, Q 2–40, both strands, four parameter sets); probabilities agree
with the Python transcription within 2e-13.

### 5.7 Strelka somatic indel model (Saunders et al. 2012)

`CallStrelkaSomaticIndel(site, options)`. Sources: [1] (joint tumor/normal allele-frequency model) and the original
Strelka grid indel caller, Illumina/strelka commit f5d2dc0a (`somatic_indel_grid.cpp`,
`starling_indel_call_pprob_digt.cpp`, `starling_indel_error_prob.cpp`, `starling_indel_report_info.cpp`,
`ref_context.cpp`), read as source; original code of this unit, no Strelka code is copied.

**Input.** Per read and per candidate allele: ln P(read | reference), ln P(read | indel), optionally ln P(read |
overlapping alternate indel), the number of non-N bases, the read length and a tier-2-only flag. Each likelihood is
that of the best alignment containing / not containing the allele, Σ over aligned non-N bases of ln(1−e) (match) or
ln(e/3) (mismatch). Candidate discovery and realignment are the caller's task; only reads spanning a breakpoint by
the minimum flank (tumor 6, normal 1) are supplied. The site also needs a reference window (repeat context) and
`options.GenomeSize`.

- **Per-read error probabilities** from the repeat context. For a homopolymer tract of length x (capped at 40):
  insertion 1−exp(−(5.03824e-7·x + 3.30572e-10·x^6.99777)); deletion 1−exp(−3.00057e-6) for x = 1, else
  1−exp(−(1.09814e-5·x + 5.19742e-10·x^6.99256)). An insertion uses the insertion rate at the reference tract length
  (indel error) and the deletion rate at the indel-allele tract length (reference error); a deletion the converse.
  Other repeat units use x = 1; complex and breakpoint alleles use the larger x = 1 rate for both.
- **Read likelihood.** With A = max(reference, alternates), N = A(1−ρ) + I·ε, H = Aρ + I(1−ε) (I the indel
  likelihood, ε / ρ the indel / reference error): reference state N, homozygous H, frequency f mixture
  N(1−p) + Hp, where p corrects f for the number of read start positions satisfying the flank on each haplotype
  (p = f for breakpoints). Each is then mixed with the non-site state: L·π_s + m^n (1−π_s), π_s = 1/(2·genome size),
  m = 0.5 (tier 1) or 0.25 (tier 2), n = non-N bases.
- **States and priors.** reference, homozygous, 0.5, 0.1–0.4, 0.6–0.9 (11). π(f_n) = (1−μ)·{1−3θ/2, θ/2, θ} on the
  first three, μ/8 elsewhere; joint π(f_n)(1−γ) for f_t = f_n, π(f_n)γ/10 otherwise. There is no strand term.
- **Outputs.** QSI = Phred of P(f_t = f_n | D). NT = the diploid normal state g ∈ {ref, hom, het} maximising
  P(somatic, f_n = g | D); QSI_NT = Phred of its complement. SGT = best joint state with a diploid normal.
- **Tiers.** Tier 1 uses tier-1 reads; tier 2 all reads with m = 0.25. QSI and QSI_NT are each the minimum;
  disagreeing NT gives `Conflict` (QSI_NT = 0). A zero tier-1 QSI ends the evaluation.
- **Multiple-allele filter** (per tier): each read's posterior over {reference, indel, alternates, non-site} is summed
  per allele over both samples. Alternates that cannot exclude one another (ranges, extended by one base, do not
  intersect) are merged out of the top two. The tier scores 0 if the candidate is not one of the two top alleles or
  the top two hold < 90% of the top three. `IsOverlap`: both top alleles are non-reference.
- **Workflow filters reported:** `Repeat` (reference repeat count > 8), `iHpol` (interrupted homopolymer > 14).
  `IsSomatic` = NT reference and QSI_NT ≥ 30. The depth and filtered-basecall-window filters need data the caller holds.

| Parameter | Default | Source |
|---|---|---|
| γ = P(S) | 1e-6 | [1]; `somatic_indel_rate`, `sindelPrior` |
| μ (shared indel noise) | 1e-7 | [1]; `shared_indel_error_rate` (workflow 1.0 BWA config ships `sindelNoise = 1e-6`) |
| θ | 1e-4 | `germlineIndelTheta` of Strelka VCF headers; `bindel_diploid_theta` default of later Strelka code |
| non-site match, tier 1 / 2 | 0.5 / 0.25 | workflow 1.0.11 `callSomaticVariants.pl` |
| minimum flank tumor / normal | 6 / 1 | `default_min_read_bp_flank`, `normal_sample_min_read_bp_flank` |
| minimum QSI_NT | 30 | workflow `sindelQuality_LowerBound` |

| Tumor ref/indel | Normal ref/indel (1 bp insertion into A5, 100 bp reads) | QSI / QSI_NT / NT |
|---|---|---|
| 30/15 | 40/0 | 59 / 59 / ref |
| 27/3 | 12/0 | 15 / 15 / ref |
| 0/40 | 20/20 | 42 / 38 / het (loss of heterozygosity) |
| 20/20 | 20/20 | 0 |

**Differences from the 2012 binary** (three implementation slips are not reproduced): (1) for complex alleles the
alignment padding `-` leaked into the repeat unit; (2) alternate-allele support of the normal and tumor samples was
listed separately instead of summed per allele in the multiple-allele filter; (3) a `static` local fixed the
per-read allele prior at its first call's value. Likelihoods are summed in double precision (the original uses float).

**Verification.** The original 2012 functions (compiled with minimal stubs, the three slips neutralised), an
independent Python transcription and `CallStrelkaSomaticIndel` gave identical RU / RC / IC / IHP, error
probabilities, QSI, NT, QSI_NT, tiers, overlap flag and SGT on 10,000 random sites (insertions, deletions, complex,
alternate alleles, both tiers) and on a further 10,000 including breakpoint alleles. With the slips left in, the
original differed in 508 (repeat fields, complex alleles) and 18 (call) of the first 10,000.

### 5.8 VarScan 2 somatic comparison (Koboldt et al. 2012)

`CallSomaticVarScan` reproduces `Somatic.comparePositions`, `VarScan.callPosition` (consensus mode) and `VarScan.getSignificance` of VarScan v2.4.6 (dkoboldt/varscan, `VarScan.v2.4.6.source.jar`; defaults of `somatic`) on per-allele read counts.

1. A site needs normal depth >= `MinCoverageNormal` (8) and tumor depth >= `MinCoverageTumor` (6); the depth is the pileup depth (default: the sum of the supplied counts, which are those left after VarScan's base-quality filter).
2. Consensus of a sample: the most frequent non-reference allele (ties: first in ordinal order) is called when it has >= `MinReads2` (2) reads and a frequency (of all reads) >= the minimum variant frequency (`MinVarFreq` 0.20, times `TumorPurity` for the tumor, divided by `NormalPurity` for the normal); the genotype is homozygous when that frequency is >= `MinFreqForHomozygous` (0.75), else heterozygous. Otherwise the sample is reference when the reference has more than `MinReads2` reads, else the site gets no call.
3. When the tumor calls a variant allele, the normal consensus sees only the reference and that allele, and its variant reads are those of that allele.
4. `SomaticPValue` (diff p): Fisher's exact test of [[normal ref, normal variant], [tumor ref, tumor variant]], right-tailed, replaced by the left tail when the right tail is >= 0.999.
5. Status: equal consensus genotypes with a reference normal, or a not significant difference (diff p > 0.05), are Reference, or Germline when the pooled variant reads against none give p <= 0.05 (`VariantPValue` output). Otherwise, when diff p <= 0.05 or the normal frequency is 0: reference normal with heterozygous tumor of a higher frequency, or homozygous tumor = Somatic; reference tumor with heterozygous normal, or heterozygous normal with homozygous tumor = LOH; the same variant allele in both = Germline (normal frequency > MinVarFreq), Somatic (tumor - normal >= 0.30), LOH (<= -0.30) or Germline (pooled p); two different heterozygous alleles with a higher tumor frequency = Somatic (the normal call is dropped as a false positive); anything else = Unknown. A not significant difference with the same variant allele is Germline when the pooled p <= `VariantPValue` (0.99), else Reference; reference normal or reference tumor = Reference; else Unknown.
6. `SomaticScore` is the VCF `SSC` (-10 log10 diff p, at most 255); `FailsStrandFilter` is the optional `--strand-filter`.

VarScan's `IndelFilter` status cannot occur in v2.4.6 (step 3 restricts the normal to the tumor allele), so it is not offered. Quality filtering of bases and reads, mpileup parsing and the post-filters (`fpfilter`, `processSomatic`) are the caller's.

**Verification.** The compiled v2.4.6 source (javac 17; pileup lines built from the counts, all bases Q40) and `CallSomaticVarScan` agree on status, variant allele, counts, genotypes, both p-values (relative 1e-9) and strand flag on 300 locked sites out of 2,500 random ones (Somatic 875, Germline 700, Reference 350, LOH 278, Unknown 125, no call 172; SNVs, indels, several alleles, non-default options). `getSignificance` equals scipy `fisher_exact` (greater, then less when >= 0.999) on 50 tables (relative 1e-9).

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

The rule of §4 is a single-site allele-fraction rule with deterministic cutoffs, not calibrated posteriors. Neither it nor the Mutect2 forms does haplotype modeling (the Mutect2 matrix form takes allele likelihoods, indels included, computed by the caller), copy-number / LOH correction, panel-of-normals or read-level artifact filtering. The Strelka model (§5.6) is the 2012 count-level SNV posterior on pre-filtered reads; the indel model (§5.7) takes realigned read likelihoods. Both lack contamination
tolerance and the depth / basecall post-call filters. The VarScan model (§5.8) works on counts the caller has already filtered. None is a substitute for a full somatic caller.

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
- Tests: [OncologyAnalyzer_CallStrelkaSomaticIndel_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_CallStrelkaSomaticIndel_Tests.cs) — §5.7
- Evidence: [ONCO-SOMATIC-001-Evidence.md](../../../docs/Evidence/ONCO-SOMATIC-001-Evidence.md)

## 8. References

1. Saunders CT, Wong WSW, Swamy S, Becq J, Murray LJ, Cheetham RK. 2012. Strelka: accurate somatic small-variant calling from sequenced tumor-normal sample pairs. Bioinformatics 28(14):1811–1817. https://doi.org/10.1093/bioinformatics/bts271
2. Kim S, Scheffler K, Halpern AL, et al. 2018. Strelka2: fast and accurate calling of germline and somatic variants. Nature Methods 15:591–594. https://doi.org/10.1038/s41592-018-0051-x
3. Benjamin D, et al. / Broad Institute. 2019. GATK Mutect2 model documentation (mutect.tex). https://raw.githubusercontent.com/broadinstitute/gatk/master/docs/mutect/mutect.tex
4. Yan YH, Chen SX, Cheng LY, et al. 2021. Confirming putative variants at ≤ 5% allele frequency using allele enrichment and Sanger sequencing. Scientific Reports 11:11640. https://doi.org/10.1038/s41598-021-91142-1
5. Koboldt DC, Zhang Q, Larson DE, et al. 2012. VarScan 2: somatic mutation and copy number alteration discovery in cancer by exome sequencing. Genome Research 22(3):568-576. https://doi.org/10.1101/gr.129684.111; source: https://raw.githubusercontent.com/dkoboldt/varscan/master/VarScan.v2.4.6.source.jar (net/sf/varscan/Somatic.java, VarScan.java, FishersExact.java)
