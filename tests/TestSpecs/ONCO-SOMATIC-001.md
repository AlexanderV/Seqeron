# Test Specification: ONCO-SOMATIC-001

**Test Unit ID:** ONCO-SOMATIC-001
**Area:** Oncology
**Algorithm:** Somatic Mutation Calling (tumor vs matched normal classification)
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Saunders et al. (2012), Strelka, Bioinformatics 28(14):1811–1817 | 1 | https://doi.org/10.1093/bioinformatics/bts271 | 2026-06-14 |
| 2 | Kim et al. (2018), Strelka2, Nature Methods 15:591–594 | 1 | https://doi.org/10.1038/s41592-018-0051-x | 2026-06-14 |
| 3 | Benjamin et al. / Broad (2019), GATK Mutect2 mutect.tex | 3 | https://raw.githubusercontent.com/broadinstitute/gatk/master/docs/mutect/mutect.tex | 2026-06-14 |
| 4 | Yan et al. (2021), Sci. Rep. 11:11640 | 1 | https://doi.org/10.1038/s41598-021-91142-1 | 2026-06-14 |

### 1.2 Key Evidence Points

1. Somatic state S = {(f_t, f_n): f_t ≠ f_n}, restricted to homozygous-reference normal genotype P(S, G_n=ref/ref|D) — Saunders et al. (2012).
2. A variant is somatic when present in the tumor and absent from the matched normal; given a matched normal, Mutect2 skips variants clearly present in the germline; "If we have no matched normal, ℓ_n = 1" — Benjamin et al. (2019).
3. Tumor limit of detection: WES VAF LoD = 5%; calls ≤ 5% VAF are frequently sequencing errors — Yan et al. (2021).
4. VAF = altReads / totalReads, continuous allele frequency compared between tumor and normal — Kim et al. (2018).

### 1.3 Documented Corner Cases

- Tumor-only mode (no matched normal) — Benjamin et al. (2019): ℓ_n = 1.
- Low tumor purity / impure samples — Benjamin et al. (2019): allele fraction deviates from diploid 1/2.
- Sub-5% VAF subclonal calls — Yan et al. (2021): frequently errors → not detected at standard LoD.
- LOH / copy-number regions over-called by raw somatic probability — Saunders et al. (2012).

### 1.4 Known Failure Modes / Pitfalls

1. Clonal-hematopoiesis (CHIP) contamination of the normal raises normal VAF → classified germline — Benjamin et al. (2019).
2. Reporting sub-5% VAF variants → false positives — Yan et al. (2021).

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `CallSomaticMutations(variants, tumorVafThreshold, normalVafThreshold)` | OncologyAnalyzer | Canonical | Core tumor/normal classification |
| `Classify(variant, ...)` | OncologyAnalyzer | Canonical | Single-variant form of the above |
| `FilterGermlineVariants(variants, ...)` | OncologyAnalyzer | Canonical | Returns somatic subset only |
| `CalculateSomaticScore(variant)` | OncologyAnalyzer | Canonical | Monotone separation score in [0,1] |
| `CallSomaticMutationsMutect2(variants, baseQuality, ...)` | OncologyAnalyzer | Canonical | Mutect2 model, one base quality (§5.7) |
| `CallSomaticMutationsMutect2(sites, ...)` | OncologyAnalyzer | Canonical | Mutect2 model, per-read qualities (§5.7) |
| `CallSomaticMutationsMutect2(Mutect2LikelihoodSite, ...)` | OncologyAnalyzer | Canonical | Mutect2 model, read x allele likelihood matrix, multiallelic / indels (§5.7) |
| `CalculateMutect2TumorLog10Odds` / `NormalLog10Odds` / `AlleleFraction` | OncologyAnalyzer | Canonical | TLOD / NLOD / AF (§5.7) |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | Somatic ⇔ f_t ≥ tumorThreshold ∧ f_n ≤ normalThreshold | Yes | Saunders 2012; Yan 2021 |
| INV-2 | f_t < tumorThreshold ⇒ NotDetected (regardless of normal) | Yes | Yan 2021 (5% LoD) |
| INV-3 | 0 ≤ SomaticScore ≤ 1; score = max(0, f_t − f_n) | Yes | derived (ASSUMPTION) |
| INV-4 | FilterGermlineVariants output = exactly the Somatic-status subset | Yes | Mutect2 (Benjamin 2019) |
| INV-5 | totalReads = 0 ⇒ VAF = 0 (allele absent at uncovered site) | Yes | VAF def. (Kim 2018) |
| INV-6 | Output count = input count; order preserved | Yes | implementation contract |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Clear somatic | tumor 25/100, normal 0/100 | Somatic, score 0.25 | Saunders 2012 (f_t≠f_n, ref/ref) |
| M2 | Germline het | tumor 48/100, normal 50/100 | Germline, score 0 | Benjamin 2019 (germline filter) |
| M3 | Sub-LoD tumor | tumor 2/100, normal 0/100 | NotDetected, score 0 | Yan 2021 (5% LoD) |
| M4 | Tumor-only mode | tumor 20/100, normal 0/0 | Somatic, score 0.20 | Benjamin 2019 (ℓ_n=1) |
| M5 | Tumor threshold boundary | tumor 5/100 (=0.05), normal 0/100 | Somatic | DefaultTumorVafThreshold=0.05 |
| M6 | Normal threshold boundary | tumor 30/100, normal 1/100 (=0.01) | Somatic, score 0.29 | DefaultNormalVafThreshold=0.01 |
| M7 | CHIP-like normal | tumor 30/100, normal 3/100 (=0.03) | Germline | Benjamin 2019 (present in normal) |
| M8 | FilterGermlineVariants | mixed panel | returns only the Somatic calls | Benjamin 2019 |
| M9 | CalculateSomaticScore | tumor 25/100, normal 5/100 | 0.20 (=0.25−0.05) | INV-3 (separation) |
| M10 | Order & count preserved | 3-variant panel | 3 calls in input order | INV-6 |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Just above normal threshold | tumor 30/100, normal 2/100 (=0.02) | Germline | f_n > 0.01 |
| S2 | Custom thresholds reclassify | tumor 3/100, normal 0, tumorThreshold=0.02 | Somatic | parameter effect |
| S3 | Score 0 when normal ≥ tumor | tumor 10/100, normal 20/100 | score 0 | max(0, f_t−f_n) |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Empty input | no variants | empty result | guard |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No prior tests existed for OncologyAnalyzer somatic calling. The class `OncologyAnalyzer` and the canonical test file are created new in this unit. (The Oncology project previously contained only `ImmuneAnalyzer`.)

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1–M10 | ❌ Missing | brand-new unit, no prior tests |
| S1–S3 | ❌ Missing | brand-new unit |
| C1, null/empty guards | ❌ Missing | brand-new unit |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/OncologyAnalyzer_CallSomaticMutations_Tests.cs` — all cases for this unit.
- **Remove:** none.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| OncologyAnalyzer_CallSomaticMutations_Tests.cs | Canonical unit fixture | 18 |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | M1 | ❌ Missing | Implemented | ✅ Done |
| 2 | M2 | ❌ Missing | Implemented | ✅ Done |
| 3 | M3 | ❌ Missing | Implemented | ✅ Done |
| 4 | M4 | ❌ Missing | Implemented | ✅ Done |
| 5 | M5 | ❌ Missing | Implemented | ✅ Done |
| 6 | M6 | ❌ Missing | Implemented | ✅ Done |
| 7 | M7 | ❌ Missing | Implemented | ✅ Done |
| 8 | M8 | ❌ Missing | Implemented | ✅ Done |
| 9 | M9 | ❌ Missing | Implemented | ✅ Done |
| 10 | M10 | ❌ Missing | Implemented | ✅ Done |
| 11 | S1 | ❌ Missing | Implemented | ✅ Done |
| 12 | S2 | ❌ Missing | Implemented | ✅ Done |
| 13 | S3 | ❌ Missing | Implemented | ✅ Done |
| 14 | C1 | ❌ Missing | Implemented | ✅ Done |
| 15 | Guards (null, neg reads, alt>total, bad threshold) | ❌ Missing | Implemented | ✅ Done |

**Total items:** 15
**✅ Done:** 15 | **⛔ Blocked:** 0 | **Remaining:** 0

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| M1–M10 | ✅ Covered | exact evidence-based values |
| S1–S3 | ✅ Covered | edge cases |
| C1 + guards | ✅ Covered | null/empty/invalid input |

---

## 5.7 2026-09 review additions — Mutect2 somatic likelihoods model

| ID | Test Case | Expected | Evidence |
|----|-----------|----------|----------|
| M11 | TLOD at 10 pileups (Q20/30/40/50) | GATK-port reference values (1e-8) | mutect.tex; SomaticLikelihoodsEngine |
| M12 | NLOD at 7 pileups | GATK-port reference values (1e-8) | SomaticGenotypingEngine.diploidAltLogOdds |
| M13 | Mixed panel via CallSomaticMutationsMutect2 (Q30) | Somatic / Germline / NotDetected / Somatic (normal 3/100: NLOD 19.66) | emit-lod 3.0, normal-lod 2.2 |
| M14 | 3/100 alt at Q30 vs Q20 | Somatic vs NotDetected | TLOD 3.23 vs 0.33 |
| M15 | Normal depth 7 vs 8 ref reads | Germline vs Somatic | NLOD 2.106 vs 2.407 |
| M16 | Tumor-only vs uncovered matched normal | Somatic (NLOD NaN) vs Germline (NLOD 0) | "no matched normal ⇒ ℓ_n = 1"; !hasNormal ∨ NLOD > 2.2 |
| C2 | Empty pileup | TLOD = NLOD = 0 | GATK evidence 0 with no reads |
| C3 | Invalid input (null, Q < 1, NaN threshold, alt > total, negative reads) | throws | contract |
| M17 | Per-read TLOD / NLOD / AF on 7 pileups (mixed, sub-18, MAPQ-capped, third-base, alt-only) | GATK-port values (1e-8) | capMinimumReadQualities; SomaticLikelihoodsEngine; addGenotypes |
| M18 | Base-quality score threshold 6 keeps Q12/Q17 | TLOD −1.3959, AF 0.02294 | --base-quality-score-threshold |
| M19 | Count form TLOD and AF at 9 pileups (incl. Q10 → Q6, empty → AF 0.5); per-read equals count form | GATK-port values (1e-8) | PairHMM threshold 18; addGenotypes |
| M20 | Per-read calls: statuses, counts, VAF, tumor / normal AF, tumor-only NaN | GATK-port values | SomaticGenotypingEngine |
| M21 | Count-form calls expose tumor / normal AF | 0.2547 / 0.1000 / NaN | addGenotypes |
| C4 | Per-read invalid input (null, quality outside 0–255, threshold < 6) | throws | GATK engine constructor |
| M22 | Matrix, two somatic alts: TLOD, NLOD, NALOD, tumor/normal AF, counts | compiled GATK 4.6.1.0 values (1e-8) | somaticLogOdds; diploidAltLogOdds; addGenotypes |
| M23 | Matrix, germline + somatic + unsupported alt | Germline / Somatic / NotDetected, GATK values | emission and germline rules |
| M24 | Matrix, indel site with continuous likelihoods, tumor-only; minAF 0.01; floor 45 / 20 / off | GATK values (Q20 floor: second alt not detected) | --minimum-allele-fraction; normalizeLikelihoods |
| M25 | Matrix with one alt | equals the count form | shared core |
| C5 | Matrix samples without reads | odds 0, AF 0.5 (biallelic subset), not emitted | GATK evidence 0 with no reads |
| C6 | Matrix invalid input (null, no alt, wrong row length, NaN, ±∞, minAF outside [0,1)) | throws; −∞ accepted under the floor | contract |

## 6. Assumption Register

**Total assumptions:** 2

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | Normal "absent" ceiling = 1% VAF (configurable parameter) | INV-1, M6, M7, S1 |
| 2 | Somatic score = max(0, f_t − f_n) | INV-3, M9, S3 |

---

## 7. Open Questions / Decisions

1. The Mutect2 somatic likelihoods model (TLOD, NLOD, allele fraction; uniform or per-read qualities) is implemented and tested (§5.7). Strelka's somatic SNV and indel models are implemented as `CallStrelkaSomaticSnv` and `CallStrelkaSomaticIndel` (sections below). `CallSomaticMutations` remains the rule-based classification per Saunders 2012 / Yan 2021; its score is a documented surrogate, not a caller LOD.

## Strelka somatic SNV model (2026-12)

Source: Saunders et al. 2012 §2.3 and the original Strelka strand-grid caller (see the Evidence addendum).
Tests: `OncologyAnalyzer_CallStrelkaSomaticSnv_Tests`.

| ID | Case | Expected |
|----|------|----------|
| STR-01 | Ten default-model pileups (somatic 25%/10%/5%, germline het/hom, LOH, normal 2/60, shallow, all ref, uncovered normal) | QSS, QSS_NT, NT, IsSomatic from the reference transcription |
| STR-02 | P(S\|D), P(G_n\|D_n) | reference values within 1e-9 |
| STR-03 | Alt on forward strand only | QSS 6 with strands; 47 without; 44 with σ = 0 |
| STR-04 | Base quality 10 / 20 / 40 | QSS 0 / 37 / 38 |
| STR-05 | μ = 1e-3; γ = 1e-4 | QSS 55; 23 |
| STR-06 | Two tiers | minimum quality; NT conflict ⇒ QSS_NT 0 |
| STR-07 | Count overload | equals unstranded reads |
| STR-08 | Invalid bases, qualities, options, alleles, one tier-2 list, nulls | argument exceptions |

## Strelka somatic indel model (2026-12)

Source: Saunders et al. 2012 and the original Strelka grid indel caller (see the Evidence addendum).
Tests: `OncologyAnalyzer_CallStrelkaSomaticIndel_Tests`.

| ID | Case | Expected |
|----|------|----------|
| STI-01 | Somatic 1 bp insertion / deletion in A5 | QSI 59, QSI_NT 59, NT ref; repeat counts; asymmetric error rates |
| STI-02 | Germline het / hom, shared noise allele, no indel | QSI 0, not somatic |
| STI-03 | Loss of heterozygosity | QSI 42, QSI_NT 38, NT het, SGT het->hom |
| STI-04 | Weak support; custom threshold | QSI_NT 15, IsSomatic only with threshold 15 |
| STI-05 | Tier-2 normal support; UseTier2 = false | 11 (tier 2) vs 49 |
| STI-06 | Tiers disagree on NT | Conflict, QSI_NT 0 |
| STI-07 | Third allele; two non-reference alleles | rejected (QSI 0); overlap flag |
| STI-08 | A9 homopolymer; interrupted homopolymer 15; CAG repeat | error rates, Repeat / iHpol flags, RU / RC / IC |
| STI-09 | Complex and breakpoint alleles | length-1 maximum error rate, no repeat unit |
| STI-10 | Invalid allele, reads, options, nulls | argument exceptions |

## VarScan 2 somatic comparison (2026-12)

Source: Koboldt et al. 2012; VarScan v2.4.6 source (see the algorithm doc §5.8).
Tests: `OncologyAnalyzer_CallSomaticVarScan_Tests`.

| ID | Case | Expected |
|----|------|----------|
| VS-01 | 300 sites run through the compiled VarScan v2.4.6 (all statuses, indels, several alleles, options) | status, allele, counts, genotypes, p-values, strand flag equal |
| VS-02 | `CalculateVarScanPValue` on 50 tables; tail choice; zero and negative counts | VarScan `getSignificance` / scipy |
| VS-03 | Defaults; worked somatic example with score | VarScan defaults; Somatic, SSC from p 2.18e-4 |
| VS-04 | Coverage below minimum; depth override | no call |
| VS-05 | Tumor purity lowers the frequency cut-off | Reference -> Somatic |
| VS-06 | Batch omits no-calls, keeps order | |
| VS-07 | Invalid reference, allele keys, counts, options, nulls | argument exceptions |
| VS-08 | Strand filter with and without strand counts | flagged / not flagged |

