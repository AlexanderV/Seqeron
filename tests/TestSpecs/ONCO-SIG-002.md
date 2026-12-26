# Test Specification: ONCO-SIG-002

**Test Unit ID:** ONCO-SIG-002
**Area:** Oncology
**Algorithm:** Mutational Signature Fitting / Refitting (NNLS) **+ De-novo Signature Extraction via NMF**
**Status:** ☐ In Progress (2026-06-23: enhancement — automatic NMF rank selection `SelectRank`, KL/Poisson objective overload of `ExtractSignatures`, and cosine reference matching `MatchToReferenceSignatures`; NNLS refitting + Frobenius extraction unchanged)
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-06-23

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Blokzijl et al. (2018), MutationalPatterns, Genome Medicine 10:33 | 3 | https://pmc.ncbi.nlm.nih.gov/articles/PMC5922316/ | 2026-06-14 |
| 2 | Rosenthal et al. (2016), deconstructSigs, Genome Biology 17:31 | 3 | https://pmc.ncbi.nlm.nih.gov/articles/PMC4762164/ | 2026-06-14 |
| 3 | Lawson & Hanson (1974), Solving Least Squares Problems, Ch. 23 (active-set NNLS) | 4 | https://en.wikipedia.org/wiki/Non-negative_least_squares | 2026-06-14 |
| 4 | Pan & Wang (2020), iMutSig | 3 | https://pmc.ncbi.nlm.nih.gov/articles/PMC7702159/ | 2026-06-14 |

### 1.2 Key Evidence Points

1. Cosine similarity sim = ΣAᵢBᵢ / (√ΣAᵢ² · √ΣBᵢ²), value in [0,1] — Source 1 (§ Mutational profile similarity); Source 4.
2. Signature refitting solves min_x ‖S·x − d‖₂², x ≥ 0 (NNLS) — Source 1 (§ Finding the contribution of known signatures).
3. Reconstructed profile = S·x (= S·W); residual T − S·W minimised; coefficients > 0; weights normalised between 0 and 1 — Source 2.
4. NNLS solved by the Lawson-Hanson active-set algorithm; when the unconstrained LS solution is already non-negative, NNLS returns it unchanged — Source 3.
5. Reconstruction cosine similarity is the quality check; ≥ 0.95 = successful reconstruction — Source 1.

### 1.3 Documented Corner Cases

- Zero observed catalog (d = 0): NNLS minimiser is x = 0; reconstruction = 0 (Source 1/3).
- Cosine similarity undefined for a zero-norm vector (division by 0) — degenerate case (Source 1/4 formula).
- Identical vectors ⇒ cosine = 1; orthogonal (disjoint support) ⇒ cosine = 0 (Source 1/4).
- Unconstrained LS coefficient negative ⇒ clamped to 0, refit on the remaining active set (Source 3).

### 1.4 Known Failure Modes / Pitfalls

1. Dividing by zero norm in cosine similarity for an empty / zero catalog — must be handled — Source 1/4 formula.
2. Returning negative exposures (biologically meaningless) — NNLS constraint x ≥ 0 forbids — Source 2/3.
3. Dimension mismatch between catalog length and signature row count — invalid input — derived from S·x shape.

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `CosineSimilarity(a, b)` | OncologyAnalyzer | Canonical | Source 1/4 formula |
| `FitSignatures(catalog, signatures)` | OncologyAnalyzer | Canonical | NNLS min ‖Sx−d‖², x≥0 (Source 1/3) |
| `ReconstructCatalog(signatures, exposures)` | OncologyAnalyzer | Canonical | S·x (Source 2) |
| `SignatureFitResult` (record) | OncologyAnalyzer | Internal | exposures + proportions + reconstruction cosine |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | CosineSimilarity ∈ [0,1] for non-negative inputs | Yes | Source 1/4 (range 0–1) |
| INV-2 | CosineSimilarity(a,a) = 1 for any non-zero a | Yes | Source 1/4 (identical ⇒ 1) |
| INV-3 | CosineSimilarity is scale-invariant: cos(a, k·b) = cos(a, b), k>0 | Yes | Source 1/4 (cosine of angle) |
| INV-4 | All fitted exposures ≥ 0 | Yes | Source 2/3 (x ≥ 0) |
| INV-5 | Fit residual SSE ‖Sx−d‖² ≤ SSE of x=0 (= ‖d‖²) | Yes | Source 1/3 (x=0 is feasible; NNLS is the minimiser) |
| INV-6 | Normalised exposures sum to 1 when Σexposures > 0 (else all 0) | Yes | Source 2 (weights normalised 0–1 as proportions) |
| INV-7 | When the unconstrained LS solution is non-negative, NNLS = that solution | Yes | Source 3 |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Cosine identical | a=b=[1,2,3] | 1.0 | Source 1/4: 14/(√14·√14)=1 |
| M2 | Cosine orthogonal | [1,0] vs [0,1] | 0.0 | Source 1/4: 0/(1·1)=0 |
| M3 | Cosine general | [1,1] vs [1,0] | 0.70710678118654752 | Source 1/4: 1/(√2·1) |
| M4 | Cosine scale-invariant | [3,4] vs [6,8] | 1.0 | Source 1/4: 50/(5·10)=1 |
| M5 | NNLS identity recovery | S=[[1,0],[0,1]], d=[3,5] | exposures=[3,5] | Source 1/3 (unconstrained LS, non-neg) |
| M6 | NNLS constraint binds | S=[[1,1],[0,1]], d=[0,1] | exposures=[0,0.5] | Source 3 active-set (clamp + refit) |
| M7 | Reconstruction = S·x | S=[[1,0],[0,1]], exposures=[3,5] | recon=[3,5] | Source 2 (R=S·W) |
| M8 | Reconstruction cosine | identity fit of d=[3,5] | reconstructionCosine=1.0 | Source 1 (quality check) |
| M9 | Normalised exposures | exposures [3,5] → proportions | [0.375,0.625], sum=1 | Source 2 (normalise 0–1) |
| M10 | All exposures non-negative | constraint-binding fit M6 | min exposure = 0 ≥ 0 | Source 2/3 (x≥0) |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Zero catalog | S=[[1,0],[0,1]], d=[0,0] | exposures=[0,0], recon=[0,0], proportions=[0,0] | Source 1/3 degenerate |
| S2 | Cosine zero vector | [0,0] vs [1,1] | 0.0 (documented) | Assumption 2 |
| S3 | Residual SSE bound | random-ish d, identity S | SSE ≤ ‖d‖² | INV-5 |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Property: scale invariance | cos(a, k·a) = 1 for several k | 1.0 | INV-3 |

### 4.4 Reference cross-checks (campaign 2026-09, B23 — scipy.optimize.nnls / Lawson-Hanson Fortran)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| R1 | scipy docstring example | S cols [1,1,0],[0,0,1]; d=[2,1,1] | x=[1.5,1]; rnorm 0.7071067811865476 | scipy `_nnls.py` Examples |
| R2 | scipy docstring negative target | d=[−1,−1,−1] | x=[0,0] | scipy `_nnls.py` Examples |
| R3 | Tiny magnitude (regression F1) | I₂, d=[3e-13,5e-13] | x=[3e-13,5e-13] (not truncated) | LH sign test `WMAX ≤ 0`; scipy |
| R4 | Positive homogeneity | M6 matrix, d=[0,c], c∈{1e-12,1e-6,1,1e6,1e12} | x=[0, 0.5c] | LH sign test; scipy |
| R5 | Non-finite input | NaN/∞ in catalog or signature | ArgumentException | scipy `asarray_chkfinite` |
| R6 | Duplicate signature | cols [s0,s0,s1], d=[2,1,1] | x=[1.5,0,1] | LH independence test (FACTOR 0.01); scipy |
| R7 | Full COSMIC v3.4 refit (+ ×1e6 regression F1) | 86 signatures, embedded TestData; 1345-mutation catalog | all 86 exposures = scipy (1e-9 rel), rnorm 21.901597834456467, cos 0.9953491259911486; terminates | scipy.optimize.nnls; MutationalPatterns fit_to_signatures |

### 4.5 deconstructSigs `whichSignatures` port (`FitSignaturesGreedy`, campaign 2026-09, B23 WP7, F41)

Tests: `OncologyAnalyzer_GreedyFit_Tests`. Oracle: the real deconstructSigs 1.9.0 R functions (`whichSignatures.R`, `internal.scripts.R`, `golden_section_search.R`, `normalize.data.R` sourced unchanged under R 4.3; data from the package `.rda`; COSMIC v3.4 from repo TestData). `FitSignatures` (NNLS) tests are untouched.

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| G1 | Vector API vs R, 249 fits | 25 random COSMIC-v2 catalogs x 9 parameter sets (default, cutoff 0.02/0.1, exome/genome/exome2genome/genome2exome, limit 3, associated 9 sigs) + 8 COSMIC-v3.4 catalogs x 3 | weights, unknown, product, diff = R to 1e-9 given R's tumor vector | deconstructSigs R |
| G2 | Counts API vs R | same 249 rows via raw counts + `NormalizeToTrinucleotideFrequencies` | tumor = R to 1e-15; weights to 1e-9 (default) / 1e-6 (tri rows: golden-section tolerance 1e-6 amplifies the 1-ulp F40 difference) | deconstructSigs R |
| G3 | Catalog = one signature | seed error 0 -> loop break | weight 1, unknown 0 | `whichSignatures.R` trace |
| G4 | Invalid input | not normalised, length mismatch, bad associated index, limit < 1, null, missing channel | Argument(Null)Exception | `stop()` in `whichSignatures` |
| G5 | Strong-peak filter removes all | only signature peaks where tumor = 0 | InvalidOperationException (R: index error) | `whichSignatures.R` |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No existing tests for signature fitting / cosine similarity in the Oncology test folder. ONCO-SIG-001 covers
  only `ClassifySbsContext` / `Build96ContextCatalog` / `EnumerateSbs96Channels` (different methods).

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1–M10 | ❌ Missing | New unit, no prior tests |
| S1–S3 | ❌ Missing | New unit |
| C1 | ❌ Missing | New unit |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_FitSignatures_Tests.cs` — all cases.
- **Remove:** none (no pre-existing file).

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| OncologyAnalyzer_FitSignatures_Tests.cs | Canonical, this unit | 14 |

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
| 15 | guards | ❌ Missing | null + dimension-mismatch throws | ✅ Done |

**Total items:** 15
**✅ Done:** 15 | **⛔ Blocked:** 0 | **Remaining:** 0

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| M1–M10 | ✅ | Exact hand-derived values from sources |
| S1–S3 | ✅ | Degenerate / invariant cases |
| C1 | ✅ | Property test (scale invariance) |
| Guards (null, dim mismatch) | ✅ | ArgumentNullException / ArgumentException |

---

## 6. Assumption Register

**Total assumptions:** 2

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | Exposure normalisation = exposures / Σexposures (proportions summing to 1; all-zero when Σ=0) | M9, S1 |
| 2 | Cosine similarity returns 0.0 when either vector has zero norm | S2 |

---

## 7. Open Questions / Decisions

0. Decision (2026-09-28): the solver is a faithful port of the Lawson-Hanson reference Fortran (`NNLS`/`H12`/`G1`,
   as shipped with SciPy) — sign-test termination, independence + ztest safeguards, Householder QR, ITMAX = 3k —
   replacing the former normal-equations variant with an absolute 1e-12 dual tolerance, which truncated tiny
   catalogs to zero and failed to terminate on the full COSMIC set at large magnitudes (R3, R7).
1. Decision: implement the Lawson-Hanson active-set NNLS (Source 3) as the deterministic solver for the
   MutationalPatterns NNLS objective (Source 1) in `FitSignatures`. deconstructSigs' greedy forward selection
   (Source 2) is a deterministic heuristic with its own result and has its own entry point,
   `FitSignaturesGreedy`: a statement-by-statement port of `whichSignatures` 1.9.0, compared with 249 fits of the
   executed R code (`OncologyAnalyzer_GreedyFit_Tests.cs`). (Until the B23 review it was not implemented.)

---

## Appendix A — De-novo NMF Signature Extraction (`ExtractSignatures`, added 2026-06-23)

### A.1 Authoritative Sources (extension)

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 5 | Lee & Seung (2001), Algorithms for NMF, NIPS 13 | 1 | https://papers.nips.cc/paper/1861-algorithms-for-non-negative-matrix-factorization (proof guide https://arxiv.org/html/2501.11341v1) | 2026-06-23 |
| 6 | Non-negative matrix factorization, Wikipedia (citing Lee & Seung) | 4 | https://en.wikipedia.org/wiki/Non-negative_matrix_factorization | 2026-06-23 |
| 7 | Alexandrov et al. (2013), Cell Reports 3(1):246–259 | 1 | https://doi.org/10.1016/j.celrep.2012.12.008 | 2026-06-23 |
| 8 | Alexandrov et al. (2020), Nature 578:94–101; COSMIC SBS96 | 1–2 | https://cancer.sanger.ac.uk/signatures/sbs/sbs96/ | 2026-06-23 |

### A.2 Key Evidence Points (extension)

1. NMF model V ≈ W·H, W ≥ 0 (channels × k = signatures), H ≥ 0 (k × samples = exposures); blind-source-separation framing — Source 7.
2. Lee & Seung Frobenius multiplicative updates (Theorem 1): H ← H ⊙ (WᵀV) ⊘ (WᵀWH); W ← W ⊙ (VHᵀ) ⊘ (WHHᵀ) — Source 5/6.
3. Objective ‖V − WH‖²_F is monotonically non-increasing under these updates (Theorem 1) — Source 5/6.
4. Fixed point at exact factorization: multiplicative factors are all-ones when V = WH — Source 6.
5. NMF is non-convex → local minimum only; initialisation-dependent; fixed seed for reproducibility — Source 5/6.
6. Each signature is L1-normalised to sum to 1 (a probability distribution over the channels) — Source 7/8 (COSMIC).

### A.3 Canonical Methods Under Test (extension)

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `ExtractSignatures(countMatrix, rank, maxIterations, tolerance, seed)` | OncologyAnalyzer | Canonical | NMF V≈WH via Lee & Seung Frobenius MU rules (Source 5/7) |
| `SignatureExtractionResult` (record) | OncologyAnalyzer | Internal | signatures (L1-normalised) + exposures + residual + iterations + objective history |

### A.4 Invariants (extension)

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-NMF-1 | All extracted signature weights ≥ 0 and all exposures ≥ 0 | Yes | Source 5/6 (MU preserve nonnegativity) |
| INV-NMF-2 | Each extracted signature is L1-normalised (Σ channels = 1) | Yes | Source 7/8 (COSMIC probability distribution) |
| INV-NMF-3 | Objective ‖V − WH‖²_F is monotonically non-increasing across iterations | Yes | Source 5/6 (Theorem 1) |
| INV-NMF-4 | Exactly factorable V = W₀·H₀ ⇒ residual → 0 at convergence | Yes | Source 6 (factors of ones at V=WH) |
| INV-NMF-5 | Planted signatures recovered up to column permutation & positive scaling (separable W₀,H₀) | Yes | Source 7 (blind source separation); separability uniqueness |

### A.5 Test Cases (extension)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Exact reconstruction | V = W₀·H₀, rank 2, tol 0 | FinalResidual < 1e-6 | Source 6 (V=WH fixed point) |
| M2 | Product recovers V | each (W·H)[c,s] ≈ V[c,s] | within 1e-3 | Source 7 (V≈WH) |
| M3 | Planted recovery | separable W₀,H₀ | each planted sig cosine ~1 with some extracted (perm/scale) | Source 7; separability |
| M4 | Nonnegativity | any input | min W ≥ 0 and min H ≥ 0 | Source 5/6 (INV-NMF-1) |
| M5 | L1 normalisation | any input | each signature sums to 1 | Source 7/8 (INV-NMF-2) |
| M6 | Monotonicity | objective history | non-increasing (within 1e-9 slack) | Source 5/6 (INV-NMF-3) |
| S1 | SBS-96 planted | 96 channels, k=2 | low relative residual; signatures 96-long, sum to 1 | Source 7/8 |
| S2 | Determinism | same seed twice | identical factors & iteration count | Source 5 (seeded init) |
| S3 | Scale absorption | exactly factorable | exposures total > 0 (scale absorbed, not zeroed) | Source 7 (W·H invariant) |
| V1–V10 | Validation | null/empty/zero-samples/ragged/negative/NaN/rank<1/rank>channels/maxIter≤0/tol<0 | throws ArgumentNullException / ArgumentException | documented failure modes |

### A.6 Coverage (extension)

Canonical file: `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_ExtractSignatures_Tests.cs` (19 tests). All cases
M1–M6, S1–S3, V1–V10 ✅ Implemented and passing. Work queue remaining = 0.

### A.7 Assumptions (extension)

| # | Assumption | Used In |
|---|-----------|---------|
| 3 | NMF objective = squared Euclidean (Frobenius), Lee & Seung Theorem 1, the default of `ExtractSignatures`; `NmfObjective.KullbackLeibler` (Theorem 2) is the default of `SelectRank`, Appendix B | M1–M6 |
| 4 | Deterministic seeded non-negative random initialisation (seed default 42) | S2 |

### A.8 Open Questions / Decisions (extension)

1. Decision: the **Frobenius** objective is the default (clean monotone-non-increase property; faithful Lee & Seung
   Theorem 1). The KL/Poisson objective followed with Appendix B.
2. `ExtractSignatures` works at a **caller-specified** k. The automatic choice by stability and error over many
   restarts is `SelectRank` (Appendix B; since the B23 review by the rules of SigProfilerExtractor, see the review sections
   at the end).
3. Planted-truth recovery (M3) uses **separable** W₀, H₀ (pure-pixel condition) so the nonnegative factorisation
   is unique up to permutation/scaling, making ground truth recoverable; verification runs to tight convergence
   (tolerance 0) since the default relative-change stop halts before full stationarity.

---

## Appendix B — ONCO-SIG-002 enhancement: rank selection + KL/Poisson objective + cosine reference matching (2026-06-23)

Closes all three clauses of LIMITATIONS §2 ("Automatic NMF rank / model-stability selection … de-novo
extraction uses the Frobenius, not the Poisson/KL, objective … extracted signatures are not auto-matched to
COSMIC references").

### B.1 Authoritative Sources (enhancement)

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 9 | Lee & Seung (2001), Theorem 2 (KL/divergence updates) | 1 | https://arxiv.org/html/2501.11341v1 ; https://proceedings.neurips.cc/paper/2000/file/f9d1152547c0bde01830b7e8bd60024c-Paper.pdf | 2026-06-23 |
| 10 | Brunet et al. (2004), PNAS 101(12):4164 (consensus / cophenetic) | 1 | https://doi.org/10.1073/pnas.0308531101 (defns via https://nimfa.biolab.si/nimfa.models.nmf.html , https://search.r-project.org/CRAN/refmans/NMF/html/cophcor.html) | 2026-06-23 |
| 11 | Islam et al. (2022), SigProfilerExtractor, Cell Genomics 2(11):100179 | 1/3 | https://doi.org/10.1016/j.xgen.2022.100179 ; https://github.com/AlexandrovLab/SigProfilerExtractor | 2026-06-23 |
| 12 | Rousseeuw (1987), silhouette width, J. Comput. Appl. Math. 20:53 | 1 | https://doi.org/10.1016/0377-0427(87)90125-7 | 2026-06-23 |

### B.2 Key Evidence Points (enhancement)

1. KL/divergence objective `D(V‖WH)=Σ(V·log(V/WH)−V+WH)`; Theorem-2 updates `H_aμ←H_aμ·(Σ_i W_ia V_iμ/(WH)_iμ)/Σ_i W_ia`, `W_ia←W_ia·(Σ_μ H_aμ V_iμ/(WH)_iμ)/Σ_μ H_aμ`; monotone non-increasing — Source 9.
2. Connectivity matrix C_ij = 1 iff samples i,j share the argmax metagene; consensus = mean connectivity over runs; cophenetic correlation = Pearson(consensus-distance, average-linkage cophenetic distance); rank = first where cophenetic begins to fall — Source 10.
3. Stability = per-signature average silhouette width across replicate runs; select rank with average stability ≥ 0.80 and minimum ≥ 0.20, plus reconstruction error — Source 11; silhouette s=(b−a)/max(a,b) — Source 12.
4. De-novo signatures matched to references by maximising cosine similarity (Hungarian) — Source 11.

### B.3 Canonical Methods Under Test (enhancement)

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `ExtractSignatures(countMatrix, rank, NmfObjective, …)` | OncologyAnalyzer | Canonical | KL/Poisson (Theorem 2) and Frobenius (Theorem 1) variants (Source 9) |
| `SelectRank(countMatrix, minRank, maxRank, …)` | OncologyAnalyzer | Canonical | cophenetic + silhouette stability + error rank selection (Source 10/11) |
| `MatchToReferenceSignatures(extracted, references)` | OncologyAnalyzer | Canonical | nearest-reference (max cosine, first on ties) label per extracted signature (MutationalPatterns `rename_nmf_signatures`) |
| `RankStability`, `RankSelectionResult`, `SignatureMatch` (records) | OncologyAnalyzer | Internal | diagnostics / outputs |

### B.4 Invariants (enhancement)

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-KL-1 | KL divergence D(V‖WH) is monotonically non-increasing across iterations | Yes | Source 9 (Theorem 2) |
| INV-KL-2 | KL extraction recovers separable planted signatures (cosine ~1) | Yes | Source 7/9 |
| INV-RS-1 | Rank 1 ⇒ cophenetic correlation = 1.0 (all-ones consensus) | Yes | Source 10 |
| INV-RS-2 | The two error quantities of a solution are those of SigProfilerExtractor: `Matrix Frobenius%` = 100·‖V − W·H‖_F/‖V‖_F over all samples, and `L2_Norm_%` of a sample = 100·‖v − W·h‖₂/‖v‖₂ with the residual norm and the percentage each rounded to 3 decimals (`calculate_similarities`); `MedianSampleRelativeL2Error` is their median. (The former wording — the mean replicate objective does not grow with the rank — had no source: no reference states it, and the reference does not report that quantity. 340 searched configurations of `SelectRank` did not falsify it, so it is not a defect, only unsourced; B23/WP24.) | Yes | Source 11 (`calculate_similarities`, `stabVsRError`) |
| INV-RS-3 | Selection is deterministic for a fixed base seed (derived seed sequence) | Yes | fixed seed convention |
| INV-MT-1 | Cosine match of a positively-scaled/exact copy of a reference = that reference, cosine 1.0 | Yes | Source 1/11 (cosine scale-invariance) |

### B.5 Test Cases (enhancement)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M-KL1 | KL monotonicity | D(V‖WH) history | non-increasing (within 1e-7 slack) | Source 9 |
| M-KL2 | KL planted recovery | separable k0=2 | both true sigs cosine > 0.999 | Source 7/9 |
| M-KL3 | KL normalisation | any input | nonneg; each signature sums to 1 | Source 8/9 |
| M-KL4 | KL determinism | same seed twice | identical factors | seeded init |
| M-KL5 | Frobenius backward-compat | default overload == explicit Frobenius | equal FinalResidual | this overload routing |
| M-RS1 | Rank selection true k | planted k0=2, ranks 1..3 | SelectedRank = 2; 3 diagnostic rows ascending | Source 10/11 |
| M-RS2 | Rank-1 cophenetic | rank 1 row | cophenetic = 1.0 | Source 10 |
| M-RS3 | The error quantities of every rank | Frobenius, ranks 1..3 | `RelativeFrobeniusError`, `SampleRelativeL2Errors` and `MedianSampleRelativeL2Error` of each diagnostic row are recomputed from its own signatures and exposures with the formulas of INV-RS-2 | Source 11 |
| M-RS4 | Selection determinism | same seed | identical report | fixed seed |
| S-RS5 | Single candidate | minRank=maxRank=2 | SelectedRank=2; 1 row | range degenerate |
| M-MT1 | Cosine match scaled/unrelated | 5·ref0, ref1 | ref0 cosine 1.0; ref1 cosine 1.0; cross < 0.5 | Source 1/11 |
| M-MT2 | One match per extracted | exact copy of ref1 | ReferenceIndex 1, cosine 1.0 | Source 11 |
| M-CH1 | The whole chain from called variants | 12 stored cases of `signature_chain_oracle.jsonl.gz` | catalog, `total_analyzed`, exome-to-genome normalisation, the solution of every rank, the selected rank, the rank-sum p-value, the COSMIC match, the NNLS and QP refit, the bootstrap replicates, the percentile interval and the signatures called present are those of the reference tools run in the same order | SigProfilerMatrixGenerator 1.6.0, deconstructSigs 1.9.0, SigProfilerExtractor 1.6.1, sigminer 2.4.1, MSA (executed) |
| V (enh) | Validation | null/minRank<1/maxRank<minRank/maxRank>channels/runs<1/threshold range; match null/mismatch/empty refs | throws | contract |

### B.6 Coverage (enhancement)

Canonical file: `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_SelectRank_Tests.cs` (21 tests). All cases
M-KL1..5, M-RS1..4, S-RS5, M-MT1..2, and validation guards ✅ Implemented and passing. Work queue remaining = 0.

### B.7 Assumptions (enhancement)

| # | Assumption | Used In |
|---|-----------|---------|
| 5 | Consensus clustering = argmax over H columns + average-linkage cophenetic distance (Brunet 2004 via nimfa/renozao-NMF) | M-RS1, M-RS2 |
| 6 | Per-signature stability = average silhouette width with cosine distance (SigProfiler "silhouette of the cluster"; Rousseeuw 1987) | M-RS1 |
| 7 | Matching = nearest reference by cosine per extracted signature (MutationalPatterns semantics) | M-MT1, M-MT2 |

### B.8 Open Questions / Decisions (enhancement)

1. KL/Poisson is offered as a caller-selectable objective (`NmfObjective.KullbackLeibler`); the original
   `ExtractSignatures` Frobenius behaviour is preserved byte-for-byte via overload routing (M-KL5).
2. `SelectRank` defaults to the KL objective (the SigProfiler choice) but accepts either; per-rank cophenetic,
   average/minimum stability, and mean reconstruction error are all returned for auditability.
3. The reference set for `MatchToReferenceSignatures` is caller-supplied (COSMIC not embedded), per the existing
   `FitSignatures` convention; "auto-matching" = labelling each extracted signature with its closest reference.


## Review 2026-12 (B23, part 2) - reference-locked tests

`SelectRank` was rebuilt on the SigProfilerExtractor 1.6.1 procedure (bootstrap replicates, GMM/100X/log2 normalisation,
Hungarian partition clustering + silhouette stability, NNLS refit errors, `stabVsRError` rank walk with `ranksums`);
the Brunet cophenetic correlation is a diagnostic (R `hclust` average-linkage port). New tests
(`OncologyAnalyzer_NmfRankSelectionReference_Tests.cs`, 32 cases) lock each deterministic component to its reference
tool: scikit-learn 1.10 `non_negative_factorization(solver="mu")` for both Lee & Seung updates, scipy
`linear_sum_assignment`, sklearn `silhouette_samples(metric="cosine")`, R 4.3 `hclust`/`cophenetic`/`cor`, scipy
`ranksums`, SigProfilerExtractor `get_normalization_cutoff` / `normalize_samples`, SigProfilerAssignment
`fit_signatures_pool` + `calculate_similarities`, the `stabVsRError` selection block, scipy `cdist(cosine)`.


## Review 2026-12 (B23, WP6) - leftovers

New class `OncologyAnalyzer_SignatureLeftovers_Tests` (tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology). Each expected value comes from the
cited tool (never from this code): numpy `corrcoef` (`StatisticsHelper.PearsonCorrelation`), scipy `rankdata`/`ranksums`
(`AverageRanks`, `RankSumPValue` up to 500 x 700 with ties), scipy `linear_sum_assignment` on `cdist(cosine)`
(`MatchToReferenceSignatures(oneToOne: true)`, 12 rectangular cases), the executed `stabVsRError` block (the two `ChooseRank`
deviation branches), and R running deconstructSigs 1.9.0 `getTriContextFraction` (`NormalizeToTrinucleotideFrequencies`, 5 catalogs x 5 methods + custom table).
Existing cophenetic tests (R `hclust`/`cor`, 1e-12) pass unchanged with the shared Pearson helper.


## Review 2026-12 (B23, WP14) - NumPy streams, GMM cutoff

| Test | Expected value from |
|------|---------------------|
| `RankSelectionReplicate_Pcg64Dxsm_EqualsSigProfiler`, `RankSelectionStarts_Pcg64Dxsm_EqualSigProfiler` (`OncologyAnalyzer_NumPyStreams_Tests`) | SigProfilerExtractor 1.6.1 `prepare_replicate` and NumPy `PCG64DXSM`, root seed 77, ranks 2-4 |
| `SelectRank_NumPyStream_IsDeterministicAndDiffersFromDefault`, `InvalidStreamOrSeed_Throws` | contract |
| `GaussianMixtureCutoff_*` (`OncologyAnalyzer_NmfRankSelectionReference_Tests`): exact cutoffs, dependence on the random state, equal components | SigProfilerExtractor `get_normalization_cutoff` with scikit-learn 1.10.0 |
| `GaussianMixtureState_IsDerivedFromTheRootSeed_AsSigProfiler` | NumPy `SeedSequence(0).generate_state(1)[0]` = 2968811710 |


## Review 2026-12 (B23, WP21) - the solutions of SelectRank

Class `OncologyAnalyzer_SigProfilerSolutions_Tests`. The oracle is `sigProfilerExtractor()` of SigProfilerExtractor 1.6.1, executed on random matrices by
`TestData/Oncology/sigprofiler_selectrank_oracle.py` (48 stored cases, 87 ranks; 57 and 111 since WP27; what is replaced is listed in the header of the script).

| Test | Expected value from |
|------|---------------------|
| `SelectRank_ReturnsTheSolutionsOfSigProfilerExtractor` (all stored cases) | oracle: samples kept, ranks evaluated, matrix given to the NMF, and per rank the signatures (1e-12), exposures, total mutations, stabilities, `L2_Norm_%`, `avgStability`, `Stability`, `Matrix Frobenius%` |
| `SelectRank_SelectsTheRankOfSigProfilerExtractor` (all stored cases) | oracle: solution and `P-value`; without a stable rank (6 cases) the smallest rank, a declared deviation |
| `Oracle_CoversTheBranches` | counts of the stored cases: samples without mutations 20, range lowered 36, both limits lowered 19, manual cutoff 15, no stable rank 6, another rank for exomes 6, another rank with the stability drop 2 |
| `SelectRank_SampleWithoutMutations_IsLeftOut`, `SelectRank_MinRankAboveTheSamples_EvaluatesTheNumberOfSamples`, `SelectRank_OneReplicate_NeedsAnAnalysisOfRankOneOnly` | `sigpro.py` `check_input_samples`, `startProcess`, `endProcess` |
| `SelectRank_NoMutationsOrLog2BelowOne_NamesTheMatrix` | contract |
| `SelectRank_Normalization_IsCheckedAsInSigProfilerExtractor`, `SelectRank_ManualCutoff_IsUsedInsteadOfTheMixtureCutoff` | `check_matrix_normalization`; `100X` = 100 x channels |
| `SelectRank_ReconstructionErrors_AreTwoQuantities` | by hand: exact two-signature matrix, replicate objectives 1, 2, 6 |
| `RefitSamples_FewMutationsOnManySignatures_LargestExposureTakesTheDifference_AsInTheReference` | executed `fit_signatures_pool`: -3 and nine times 1 |
| `GetSelectedSolution_ResultWithoutSolutions_Throws`, `ExtractSignatures_ToleranceNotANumber_Throws`, `ExtractSignatures_LargestIterationLimit_DoesNotReserveMemory` | contract |

## Review 2026-12 (B23, WP27) - exome and stability drop, standard errors, replicate fits, equal costs

The oracle of WP21 now also stores H, the standard errors, the convergence table and the rank choice under the four settings of the two options (57 cases, 111 ranks).

| Test (class `OncologyAnalyzer_SigProfilerSolutions_Tests`) | Expected value from |
|------|---------------------|
| `SelectRank_ExomeAndStabilityDrop_SelectTheRankOfSigProfilerExtractor` (57 cases) | oracle: solution and `P-value` for `exome`, `allow_stability_drop` and both |
| `SelectRank_ExomeAndStabilityDrop_ArePassedToTheRankChoice` | the public method against `ChooseRank` on a matrix with rank 3 by default, 4 for exomes and 2 with the stability drop |
| `SelectRank_StandardErrorsAndReplicateFits_AreThoseOfSigProfilerExtractor` (57 cases) | oracle: `reclustering`, `replicate_diagnostics` |
| `SelectRank_EightSignatures_AverageStabilityIsThatOfNumPy` | oracle, case 10191: `avgStability` 0.29; the plain sum gives 0.30 |
| `MeasureReplicate_UndefinedAndInfiniteValues_AsInReplicateDiagnostics` | executed `replicate_diagnostics` |
| `SelectRank_OneReplicate_HasNoStandardErrors` | `scipy.stats.sem` of one value |
| `SelectRank_ConvergenceIterations_AreZeroWhenTheLimitEndsTheReplicate` | `nmf_cpu.py`: the index is set on convergence only |
| the matrix given to the NMF is now compared exactly (was 1e-12 percent) | oracle |

| Test (class `OncologyAnalyzer_NmfRankSelectionReference_Tests`) | Expected value from |
|------|---------------------|
| `SolveAssignment_EqualCosts_GivesTheAssignmentOfScipy` (8 matrices) | executed `scipy.optimize.linear_sum_assignment` 1.18.1 |
| `MatchToReferenceSignatures_OneToOne_EqualSignatures_ArePairedAsInTheReference` (7 cases) | executed `cdist(cosine)` and `linear_sum_assignment` |
| `MatchToReferenceSignatures_EqualCosines_NamesTheReferenceOfMutationalPatterns` | executed `rename_nmf_signatures` |

## Review 2026-12 (B23, WP31) - the fit of the samples

The oracle now also stores the statistics of every sample and their summary per rank (57 cases, 111 ranks: 4 280 and 1 110 values).

| Test (class `OncologyAnalyzer_SigProfilerSolutions_Tests`) | Expected value from |
|------|---------------------|
| `SelectRank_SampleFits_AreThoseOfSigProfilerExtractor` (57 cases) | oracle: `calculate_similarities` of the solution, the columns `Mean Sample L1%` to `Minimum Correlation` of `stabVsRError` |
| `MeasureSample_NegativeReconstruction_AsInCalculateSimilarities` | executed `calculate_similarities`: divergence 1000 |
| `SummarizeSampleFits_UndefinedAndInfiniteValues_AsInStabVsRError` | executed `stabVsRError`: undefined values are left out, all undefined gives NaN |
| `SummarizeSampleFits_EightSamples_MeansAreThoseOfPandas` | executed `stabVsRError`: 0.641 and 0.496; the plain sum gives 0.640 and 0.497 |
| `SelectRank_SampleWithoutMutations_IsLeftOut` | one `SampleFit` per sample kept |

| Test (other classes) | Expected value from |
|------|---------------------|
| `MeasureSolution_RelativeL2Norms_Match_SigProfilerAssignment` (`OncologyAnalyzer_NmfRankSelectionReference_Tests`) | as before under the name `RelativeErrors_Match_SigProfilerAssignment` |
| `CosineSimilarity_NonFiniteOrOverflowingValues_AreThoseOfSigProfilerExtractor` (`OncologyAnalyzer_FitSignatures_Tests`, 9 cases) | executed `cos_sim`: NaN or 0.0 |
| `CosineSimilarity_SquaresBelowTheSmallestDouble_CountAsZeroVector` | documented behaviour of the library; the reference gives NaN or infinity |

## Review 2026-12 (B23, WP32) - decomposition, penalised refit, start values, correlation distance

| Test (class `OncologyAnalyzer_SignatureDecomposition_Tests`) | Expected value from |
|------|---------------------|
| `DecomposeSignatures_GivesTheMixturesOfSigProfilerAssignment` (44 cases, 92 signatures) | executed `spa_analyze()`: list of signatures, novel ones, shares, L1 %, L2 %, cosine, divergence, correlation |
| `AssignSignatures_GivesTheActivitiesOfSigProfilerAssignment` (44 cases, 168 refitted samples) | the same: activities and the eight values of `calculate_similarities` for both refits |
| `DecomposeAndAssignSignatures_IsTheChainOfTheThreeSteps` (the cases without mouse genome) | the two tests above: same results in one call |
| `DecomposeSignatures_SmallContribution_IsNotWorthTheAddPenalty`, `DecomposeSignatures_HinderedSignature_NeedsMoreEvidence` | by hand: references that are single channels |
| `DecomposeSignatures_NoCommonChannel_IsNovelWithoutContributions`, `DecomposeSignatures_OnlyBackgroundReferences_GivesTheirFit`, `AssignSignatures_SampleWithoutMutationsOrOverlap_HasNoExposure` | contract; the reference stops |
| `AssignSignatures_NovelSignatureNamedLikeABackgroundSignature_IsNoBackground` | contract (declared deviation) |
| `RoundConservingSum_LargestGainsGiveOneBack` (3 cases) | executed `roundConserveSum` |
| `NameDeNovoSignatures_CountsInLetters` | `make_letter_ids`: A to Z, AA to ZZ |
| `DecomposeSignatures_InvalidInput_Throws` (18 cases), `AssignSignatures_InvalidInput_Throws` | contract |

| Test (class `OncologyAnalyzer_NmfInitialization_Tests`) | Expected value from |
|------|---------------------|
| `NndsvdFactors_AreThoseOfSigProfilerExtractor` (20 matrices, 4 starts) | executed `_initialise_wh` |
| `NndsvdFactors_ChannelWithoutMutations_KeepsTheFirstComponent` | declared deviation from `nndsvd.py` |
| `ExtractSignatures_SvdStart_DoesNotDependOnTheSeedUnlessItDrawsNumbers`, `SelectRank_StartWithoutRandomNumbers_GivesIdenticalReplicatesWithoutResampling` | definition of the starts |
| `ExtractSignatures_SvdStart_ReachesTheOptimum` (5 starts), `ExtractSignatures_ZerosOfTheSvdStart_CanGrow`, `ExtractSignatures_ZerosOfTheSvdStart_AreAwaitedByTheTolerance` | a matrix with a known optimum; exact factorisation |
| `SelectRank_ConstantSignature_HasNoCorrelationAndCountsAsUnrelated` | declared deviation; the reference stops |
| `Options_Undefined_Throw` | contract |

| Test (other classes) | Expected value from |
|------|---------------------|
| all oracle tests of `OncologyAnalyzer_SigProfilerSolutions_Tests` for 7 more cases (64 in all) | `sigProfilerExtractor(clustering_distance="correlation")` |
| `SelectRank_CorrelationDistance_IsNotTheCosineDistance` | the same cases with the default distance have other stabilities |
| `Oracle_CoversTheBranches` | counts of the stored cases, now 64: samples without mutations 25, range lowered 39, both limits 19, manual cutoff 18, no stable rank 6, another rank for exomes 7, with the stability drop 2 |
| `SingularValueDecomposition_Tests` | by hand (values √45 and √5); orthonormal vectors and U·S·Vᵀ = A for five shapes; zero, empty and rank-deficient matrices |

### Addendum 2026-12-26 (B23 WP33): channel labels and the fits of the samples

| Test | What it covers | Expected value from |
|------|----------------|---------------------|
| `Chain_FromVariantsToTheActiveProcesses_IsThatOfTheReferenceTools` (M-CH1) | steps 4 to 6 with the labelled overloads (F176); `RankSolution.SampleFits` and `RankStability.SampleFits` of every rank in the chain (A4-8) | executed originals; key `fits` of `signature_chain_oracle.jsonl.gz` = the values that `sigProfilerExtractor()` writes for the samples and the ranks |
| `Chain_WithChannelLabels_IsThatOfTheVectorsInFileOrder` | `ExtractSignatures`, `SelectRank`, `FitSignaturesGreedy`, `DecomposeAndAssignSignatures` for catalogs with labels, in any order of the entries; `Channels`, `GetLabelledSignatures()` | the overloads for vectors in the order of the COSMIC files |
| `LabelledOverloads_PassEveryOptionOn` | every optional argument of the overloads with labels, with values that change the result of the overload for vectors | the overloads for vectors |
| `LabelledOverloads_RefuseOtherChannels` | a missing, an additional and a different label; results without labels | contract |

Sensitivity: 6 single changes (one round) in the overloads with labels. 5 were found at once. The distance that `SelectRank` did not pass on was not; `LabelledOverloads_PassEveryOptionOn` was added for it and finds it.

### Addendum 2026-12-26 (B23 WP34): other classes than SBS-96, `cosmic_fit`, probabilities

`OncologyAnalyzer_SignatureClasses_Tests`; expected values from the executed `spa_analyze()` of SigProfilerAssignment 1.1.6 unless noted (`sigprofiler_assignment_classes_oracle.jsonl.gz`, 45 cases).

| Test | What it covers | Expected value from |
|------|----------------|---------------------|
| `DecomposeAndAssignSignatures_AllClasses_GivesTheResultOfSigProfilerAssignment` | SBS-96, DBS-78, ID-83, CN-48, SV-32, SBS-1536 and SBS-288 with and without collapsing: decompositions, both refits, fits, probabilities per channel and per mutation, excluded subgroups | `spa_analyze(decompose_fit_option, denovo_refit_option)` |
| `AssignSignatures_ToTheReferences_IsCosmicFit` | the same samples fitted to the references | `spa_analyze(cosmic_fit_option)` |
| `DecomposeSignatures_WithLabels_IsTheMiddleStepOfTheChain` | labelled overload, `Channels`, `GetLabelledSignatures()` | the chain |
| `SignatureSubgroups_AreThoseThatSigProfilerAssignmentLeavesOut` | the 14 groups for SBS, DBS and ID | the signatures that `cosmic_fit` left out of a list of 600 names per class |
| `DeNovoNames_GoByTheNumberOfChannels` | names for 11 numbers of channels | executed `sigProfilerExtractor()` 1.6.1; `SBS4608A` from its source |
| `AssignSignatures_ExcludedSignature_GetsNoMutations`, `DecomposeAndAssignSignatures_ExclusionIsForTheReferencesOnly` | `ExcludedSignatures` | by hand (one channel per signature) |
| `GetMutationTypeProbabilities_IsTheShareOfTheReconstruction`, `GetMutationProbabilities_JoinsByTheChannelsOfTheAssignment` | values, NaN, 96 and 1 536 channels, refused input | by hand |
| `LabelledOverloads_InvalidInput_Throws`, `Oracle_CoversTheClassesAndOptions` | contract; the stored cases have every class and option | contract |

Sensitivity: 22 single changes (one round) in the new code of WP34. 21 were found at once. The labels of the decomposition in the chain were not compared; `DecomposeSignatures_WithLabels_IsTheMiddleStepOfTheChain` now does it.

### Addendum 2026-12-26 (B23 WP36): property and fuzz tests

All of them are heavy-tier tests (`Category=Property`, `Fuzzing`, `Metamorphic`). The fuzz tests have fixed seeds; the FsCheck properties draw new seeds in every run and report the one that fails. The invariants were read in the source of the original or in the documentation of the method, and were tried once with ten times the cases given here.

| Test | Invariant | Cases |
|------|-----------|-------|
| `OncologySignatureProperties.ExtractSignatures_RandomMixtures_AreDistributionsAndNoUpdateRaisesTheObjective`, `ExtractSignatures_NndsvdStart_SamplesInAnotherOrderHaveTheirExposures` | signatures add up to 1; the objective does not rise; the order of the samples does not matter | 100, 100 |
| `NndsvdFactors_RandomMatrices_AreNonNegativeAndNeedNoSeed`, `SingularValueDecomposition_RandomMatrices_IsOrthonormalAndGivesTheMatrix` | definition | 200, 300 |
| `MatchToReferenceSignatures_OneToOne_HasTheLargestSumOfAllAssignments` | the exhaustive search over all assignments | 300 |
| `DecomposeAndAssignSignatures_RandomMixtures_AssignWholeMutationsSampleBySample`, `OverloadsWithLabels_ShuffledCatalogs_GiveTheResultOfTheMatrix` | whole numbers that miss at most one mutation per signature; percentages and probabilities add up to 100 and 1; the order of the samples and of the labels does not matter | 60, 40 |
| `SelectRank_OneSeed_GivesOneResultWithTheTotalsOfTheSamples` | the same seed, the same result | 12 |
| `FitSignaturesGreedy_Counts_DependOnTheFractionsOnly` | a multiple of the catalog has the same weights | 200 |
| `OncologySignatureGreedyFuzzTests.FitSignaturesGreedy_ExtremeValues_…`, `DecomposeAndAssignSignatures_ExtremeValues_…` | finite weights and whole numbers, or the documented exception | 2 000, 600 |
| `OncologyAnalyzer_SignatureDecomposition_Tests.AssignSignatures_RoundingLeavesNoOverlap_KeepsTheRoundedExposures` (2 cases) | F193. Executed SigProfilerAssignment 1.1.6, the steps of `process_sample`: [0, 4090] and [0, 4090, 0] | failed before the change |

F193: with a negative weight in a signature the rounding can leave only signatures without overlap with the sample. `AssignSignatures` and `DecomposeAndAssignSignatures` then ended with an undocumented `InvalidOperationException`. The original keeps the rounded exposures. Found with
ten times the cases of the fuzz test (seed 1331), not with the 600 cases above; the unit test holds it.

F194: `SingularValueDecomposition` (start values of the `Nndsvd` start) had two limits for the rounding error. For a small matrix without full rank a value between them was returned with vectors that were not orthogonal (42 of 200 000 matrices with at most 9 rows and columns, 0 of 1 000 000 after the
change). For 96 channels the two limits leave no gap. Found by the property test in one of its later runs, not in the run with ten times the cases; `SingularValueDecomposition_Tests.Compute_ValueBelowTheLimitOfTheRotations_IsZeroWithoutVectors` holds it.

The mutation check of WP36 is described in ONCO-FUSION-001.

## Addendum 2026-12-26 (B23 WP37)

`NameDeNovoSignatures_CountsInLetters` also has a signature that is null, in the first and in a later place and for the overload with a prefix: `ArgumentException` (F197). Before the change the first place gave a `NullReferenceException` and a later one a named signature without weights.
