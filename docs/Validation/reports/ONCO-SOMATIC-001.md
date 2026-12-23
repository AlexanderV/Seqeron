# Validation Report: ONCO-SOMATIC-001 — Somatic Mutation Calling

- **Validated:** 2026-06-16   **Area:** Oncology
- **Canonical method(s):** `OncologyAnalyzer.CallSomaticMutations`, `OncologyAnalyzer.Classify`, `OncologyAnalyzer.FilterGermlineVariants`, `OncologyAnalyzer.CalculateSomaticScore`
- **Stage A verdict:** PASS
- **Stage B verdict:** PASS

## Stage A — Description

### Sources opened & what they confirm (retrieved this session)

1. **Yan et al. 2021, Sci. Rep. 11:11640** — WebFetched `nature.com/articles/s41598-021-91142-1` (via IDP redirect chain). Verbatim: *"WES has a mutation limit of detection (LoD) at variant allele frequencies (VAF) of 5%."* and *"Putative mutations called at ≤ 5% VAF are frequently due to sequencing errors, therefore reporting these subclonal mutations incurs risk of significant false positives."* Of 226 sub-5% calls, 52% were false positives on orthogonal confirmation (82% in cancer genes). → Confirms the τ_t = 0.05 tumor LoD gate and that the gate is applied first.
2. **GATK Mutect2 `mutect.tex`** — WebFetched `raw.githubusercontent.com/broadinstitute/gatk/master/docs/mutect/mutect.tex`. Verbatim: *"If we have no matched normal, ℓ_n = 1."* Germline filter compares three unnormalized probabilities — germline het in normal (∝ 2f(1−f)·ℓ_n·(1−π)), germline hom-alt (∝ f²), and somatic tumor-only (∝ (1−f)²·ℓ_t^S·π); germline error probability = normalized sum of the first two. → Confirms tumor-only mode (f_n = 0 surrogate for ℓ_n = 1) and that a variant clearly present in the matched normal is treated as germline.
3. **Strelka / Saunders 2012; Illumina somatic-caller technotes** — WebSearched. Confirms the somatic concept: somatic = present in tumor and *absent* in matched normal; Strelka's Bayesian model represents continuous allele frequencies for tumor and normal and leverages the expected (ref/ref) normal genotype; VAF = variant-supporting reads / total coverage at the site.

### Formula check
- **VAF** `f = altReads / totalReads`, `totalReads = 0 ⇒ 0` — matches GATK `AD` convention (alt AD / Σ AD) and the Illumina/Strelka definition.
- **Decision rule** `f_t < τ_t → NotDetected`; `f_t ≥ τ_t ∧ f_n ≤ τ_n → Somatic`; else `Germline` — faithfully realises "present in tumor (above LoD), absent in normal." The LoD gate first (INV-2) matches Yan 2021. Boundaries inclusive (`≥ τ_t`, `≤ τ_n`).
- **Score** `max(0, f_t − f_n)` — an explicitly-documented monotone surrogate (ASM-02), bounded [0,1] since both VAFs ∈ [0,1]. Not presented as a caller LOD.

### Edge-case semantics
Tumor-only (normal total 0 ⇒ f_n = 0 ⇒ Somatic, the ℓ_n = 1 analogue), sub-5% tumor (NotDetected), CHIP-like normal above τ_n (Germline), f_n ≥ f_t (score 0), empty input (empty). All defined and sourced.

### Independent cross-check (hand-computed, τ_t=0.05, τ_n=0.01)
| Row | f_t | f_n | Branch | Status | Score |
|-----|-----|-----|--------|--------|-------|
| A 25/100,0/100 | 0.25 | 0.00 | f_t≥τ_t, f_n≤τ_n | Somatic | 0.25 |
| B 48/100,50/100 | 0.48 | 0.50 | f_n>τ_n | Germline | 0 |
| C 2/100,0/100 | 0.02 | 0.00 | f_t<τ_t | NotDetected | 0 |
| D 30/100,3/100 | 0.30 | 0.03 | f_n>τ_n | Germline | 0 |
| E 20/100,0/0 | 0.20 | 0.00 | f_n≤τ_n | Somatic | 0.20 |
| F 5/100,0/100 | 0.05 | 0.00 | f_t=τ_t (incl.) | Somatic | 0.05 |
| G 30/100,1/100 | 0.30 | 0.01 | f_n=τ_n (incl.) | Somatic | 0.29 |

### Findings / divergences
The two ASSUMPTIONs (τ_n = 1% fixed normal ceiling; score = max(0, f_t − f_n)) are honestly labelled as simplifications of the Bayesian callers and are not claimed to be sourced caller outputs. τ_n is exposed as a configurable parameter. No biological or mathematical error. **Stage A: PASS.**

## Stage B — Implementation

### Code path reviewed
- `OncologyAnalyzer.cs:213-229` `CallSomaticMutations` (null + threshold guards, per-variant delegate, order preserved).
- `OncologyAnalyzer.cs:234-267` `Classify` (VAF computation, three-branch decision, score gated on Somatic).
- `OncologyAnalyzer.cs:284-294` `FilterGermlineVariants` (Somatic subset, order preserved).
- `OncologyAnalyzer.cs:309-327` `CalculateSomaticScore` (`max(0, f_t − f_n)`).
- `OncologyAnalyzer.cs:617-643` `CalculateVaf` (alt/total, non-negative + alt≤total guards, 0-coverage⇒0), `ValidateThreshold` ([0,1] + NaN).

### Formula realised correctly?
Yes. The decision order (LoD gate first, then normal-absence) and inclusive boundaries match Stage A exactly. Score gated to 0 for non-Somatic. VAF and validation match the contract.

### Cross-verification table recomputed vs code
All 7 hand-computed rows above reproduce the code's output and the test expectations exactly (verified by running the fixture; boundaries F/G confirm inclusivity). Score M9 = 0.25 − 0.05 = 0.20 and S3 (f_n ≥ f_t) = 0 confirmed.

### Variant/delegate consistency
`CallSomaticMutations` delegates to `Classify`; `FilterGermlineVariants` delegates to `CallSomaticMutations` then filters Status==Somatic; `CalculateSomaticScore(VariantObservation)` and the private `(f_t,f_n)` overload agree. Consistent.

### Test quality audit (HARD gate)
- **Sourced, not code-echoed:** statuses trace to the somatic-state definition (Strelka), the 5% LoD (Yan 2021), and the matched-normal rule (Mutect2); scores to the documented max(0,f_t−f_n). Exact values (`Within(1e-10)`), not ranges. No tautologies.
- **No green-washing:** no assertion weakened, no tolerance widened, no skip/ignore, no expected value bent to actual.
- **Coverage gap found & fixed:** the non-negative-read guard (contract §3.3) was exercised only on the sibling `CalculateVAF`, not on this unit's `Classify`/`CallSomaticMutations` path; and the public single-variant `Classify` overload's three branches were tested only indirectly. Added two tests:
  - `Classify_NegativeReadCounts_Throw` — negative tumor alt, normal alt, and tumor total each throw `ArgumentOutOfRangeException`.
  - `Classify_SingleVariant_CoversAllThreeBranches` — Somatic / Germline / NotDetected directly via `Classify` with sourced thresholds.
  Fixture 18 → 21.
- **Honest green:** full unfiltered `dotnet test` = **6621 passed, 0 failed**; `dotnet build` 0 errors. The 4 build warnings are pre-existing in unrelated `ApproximateMatcher_EditDistance_Tests.cs`; the changed test file is warning-free.

### Findings / defects
No code defect; no description defect. One test-coverage gap (negative-read guard + direct `Classify` branches) — fixed in this session. Logged as **A41** in `FINDINGS_REGISTER.md`. **Stage B: PASS.**

## Verdict & follow-ups
- **Stage A: PASS** — biology/maths correct and sourced; simplifications honestly labelled.
- **Stage B: PASS** — code faithfully realises the validated rule; tests now cover all four public methods, all three classification branches, the boundaries, the score formula, and all documented error cases (null, empty, bad threshold, alt>total, negative reads).
- **End-state: CLEAN.** Test-quality gate: PASS (after adding the two missing-coverage tests).

---

## 2026-09 review (campaign review-2026-09, batch B22)

- **Reviewed:** 2026-09-28. **Code:** `OncologyAnalyzer.SomaticCalling.cs` (`CallSomaticMutations`, `Classify`, `FilterGermlineVariants`, `CalculateSomaticScore`).
- **Stage A:** PASS-with-fixes (description). The VAF-threshold rule and its sources (Yan 2021 5% LoD; Strelka ref/ref normal; Mutect2 ℓ_n = 1) re-confirmed; the doc's claim that the Mutect2 TLOD/NLOD model is "out of scope" was not justified under campaign rule 2 — the model is fully specified in `mutect.tex` + GATK source and computable from read counts.
- **Stage B:** PASS for the four existing methods (decision order, inclusive boundaries, exact double comparisons at 5/100 and 1/100, NaN-guarded thresholds, order preservation re-traced; no defect). Private-score XML doc contained a meaningless "f_t × (f_t − f_n) / f_t" formula — cleaned to `max(0, f_t − f_n)`.
- **Rule 2 (real algorithm implemented):** added `CallSomaticMutationsMutect2`, `CalculateMutect2TumorLog10Odds`, `CalculateMutect2NormalLog10Odds` + `Mutect2SomaticCall` — the GATK Mutect2 somatic likelihoods model (mean-field Dirichlet evidence, flat prior, convergence 0.001; Pair-HMM ε/3 mismatch; Q45 mismapping cap; TLOD > 3.0 emit, NLOD > 2.2 somatic, tumor-only skips NLOD). Count form assumes one base quality for all reads (exact for uniform Q; the only evidence `VariantObservation` carries). Existing VAF-threshold API kept unchanged (documented as a VAF rule, cross-referenced to the model).
- **Numerical confirmation:** per-read Python port of GATK `SomaticLikelihoodsEngine.logEvidence` / `somaticLogOdds` / `diploidAltLogOdds` (scipy digamma/gammaln) vs C#: agreement < 1e-8 on 10 TLOD and 7 NLOD pileups; variational TLOD vs exact flat-prior marginal likelihood (numerical integration): 61.5425 vs 61.5429 (75/25 Q30), 3.2296 vs 3.2318 (97/3 Q30).
- **Tests added:** 23 cases (fixture 20 → 43) (TLOD ×10, NLOD ×7, empty pileup, mixed panel, Q-dependence, normal-depth 7 vs 8, tumor-only vs uncovered normal, invalid input).
- **Remaining simplification:** reads carry no individual base qualities / fragments / haplotypes; FilterMutectCalls, local assembly and germline-resource priors are out of scope (need read-level data / gnomAD).
- **End-state:** CLEAN.

### Audit WP6 (2026-12-23) — per-read qualities and allele fraction

- Added: `CallSomaticMutationsMutect2(IEnumerable<Mutect2ReadEvidence>, ...)` (per-read base / mapping qualities,
  third-base reads), `Mutect2Pileup` overloads of TLOD / NLOD, `CalculateMutect2AlleleFraction`, and
  `Mutect2SomaticCall.TumorAlleleFraction` / `NormalAlleleFraction` (GATK `addGenotypes` AF).
- Fixed: the count form ignored GATK's quality preprocessing (Q < 18 → 6); the "exact for uniform Q" claim was false
  below Q18.
- Cross-check: per-read Python port of the GATK code, agreement within 1e-8 (table in the Evidence file).
- The "reads carry no individual base qualities" limitation above no longer applies. Still not modelled (need full
  reads or external resources): local assembly, haplotype Pair-HMM, overlapping-mate quality capping, germline-resource
  priors, FilterMutectCalls; multiallelic sites.

### Audit WP7 (2026-12-23) — Strelka somatic SNV model

- Added `CallStrelkaSomaticSnv` (per-read and count overloads): the Saunders 2012 joint tumor/normal allele-frequency
  SNV model (QSS, QSS_NT, NT). No indel model, realignment or post-call filters.
- Cross-check: the 2012 Strelka functions compiled with stubs, a Python transcription and the C# code gave identical
  QSS / QSS_NT / NT on 3000 random pileups (Evidence, "Addendum 2026-12").
- The statements above that the Bayesian callers are only simplified by the VAF rule apply to `CallSomaticMutations`
  alone; the Mutect2 and Strelka models are separate methods.

### Audit WP9 (2026-12-23) — Strelka somatic indel model

- Added `CallStrelkaSomaticIndel` (Saunders 2012 / original grid indel caller): QSI, QSI_NT, NT, two tiers,
  homopolymer error model, multiple-allele filter, repeat context. Input is per-read allele log-likelihoods;
  realignment is the caller's job. Shares the joint-posterior and tier-combination code with the SNV model.
- Cross-check: original 2012 functions, Python transcription and C# identical on 20,000 random sites (Evidence,
  "Addendum 2026-12: Strelka somatic indel model").
- Supersedes the "No indel model" statement of WP7.

### Audit WP10 (2026-12-23) — Mutect2 on a read x allele likelihood matrix

- Added `CallSomaticMutationsMutect2(IEnumerable<Mutect2LikelihoodSite>, ...)`: per-alt TLOD / NLOD / NALOD and allele
  fractions for N alleles; the biallelic forms share the same core.
- Cross-check: compiled GATK 4.6.1.0 classes, 1500 random sites, max relative difference 1.8e-9.
- Supersedes the "multiallelic sites" item of the WP6 list above. Realignment / Pair-HMM stay with the caller.

