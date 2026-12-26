# Evidence Artifact: ONCO-SIG-002

**Test Unit ID:** ONCO-SIG-002
**Algorithm:** Mutational Signature Fitting / Refitting (NNLS decomposition + cosine similarity)
**Date Collected:** 2026-06-14

---

## Online Sources

### MutationalPatterns (Blokzijl et al. 2018, Genome Medicine 10:33)

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC5922316/
**Accessed:** 2026-06-14 (retrieved via WebFetch of the PMC article page)
**Authority rank:** 3 (reference implementation in an established, peer-reviewed bioinformatics library)

**Key Extracted Points:**

1. **Cosine similarity (verbatim, section "Mutational profile similarity"):**
   `simAB = α = Σᵢ₌₁ⁿ Aᵢ Bᵢ / ( √(Σᵢ₌₁ⁿ Aᵢ²) · √(Σᵢ₌₁ⁿ Bᵢ²) )`, comparing two mutational profiles A and B
   as non-negative vectors with n mutation types; "The result ranges from 0 (independent) to 1 (identical)."
2. **NNLS refitting (verbatim, section "Finding the contribution of known signatures in mutation catalogues"):**
   `min_x ‖ S · x − d ‖₂²,  where x ≥ 0`, where S = signature matrix, x = signature contribution
   (weight) vector, d = the original 96-mutation count vector for a sample. Described as "a constrained
   version of the least-squares problem where the weights are not allowed to become negative," solved with
   an active-set method.
3. **Reconstruction quality:** the cosine similarity between the original profile and the reconstructed
   profile (S·x) is the quality check; profiles with similarity ≥ 0.95 indicate successful reconstruction.

### deconstructSigs (Rosenthal et al. 2016, Genome Biology 17:31)

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC4762164/
**Accessed:** 2026-06-14 (retrieved via WebFetch of the PMC article page)
**Authority rank:** 3 (reference implementation, peer-reviewed)

**Key Extracted Points:**

1. **Reconstruction model:** the reconstructed profile is `S·W` (signatures matrix times weights); the
   residual `R = T − (S·W)` between tumour profile T and reconstruction is minimised.
2. **Non-negativity (verbatim):** "any coefficient must be greater than 0, as negative contributions make
   no biological sense."
3. **Normalisation (verbatim):** "the weights W are normalized between 0 and 1," functionally producing
   proportions of signature contribution.
4. **Error metric (verbatim):** weights are chosen by "minimizing the sum-squared error (SSE) between the
   mutational profile of the tumor sample T and the mutational signature S."

### Non-negative least squares — Lawson & Hanson active-set algorithm (Wikipedia, citing Lawson & Hanson 1974)

**URL:** https://en.wikipedia.org/wiki/Non-negative_least_squares
**Accessed:** 2026-06-14 (retrieved via WebFetch; primary source: Lawson C.L., Hanson R.J. (1974),
*Solving Least Squares Problems*, Prentice-Hall, Ch. 23)
**Authority rank:** 4 (Wikipedia citing the primary Lawson-Hanson text; the algorithm itself is the cited primary)

**Key Extracted Points:**

1. **Problem statement (verbatim):** `argmin_x ‖ A x − y ‖₂²  subject to  x ≥ 0`.
2. **Active-set algorithm (verbatim steps):**
   - Initialise: P = ∅; R = {1,…,n}; **x** = 0; **w** = Aᵀ(**y** − A**x**).
   - Main loop while R ≠ ∅ and max(**w_R**) > ε: find j∈R at max(**w_R**); move j from R to P.
   - Let A_P = A restricted to P; set s_P = ((A_P)ᵀ A_P)⁻¹ (A_P)ᵀ **y**; s_R = 0.
   - Inner loop while min(s_P) ≤ 0: α = min( x_i / (x_i − s_i) ) over i∈P with s_i ≤ 0;
     **x** = **x** + α(**s** − **x**); move indices with x_j ≤ 0 from P to R; recompute s_P, s_R = 0.
   - Set **x** = **s**; update **w** = Aᵀ(**y** − A**x**).
   - Terminate when R = ∅ or max(**w_R**) ≤ ε.
3. **Equivalence:** when the unconstrained least-squares solution is already non-negative, NNLS returns it
   unchanged (no constraint is active).

### iMutSig (Pan & Wang 2020, F1000Research) — cosine similarity for signature comparison

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC7702159/
**Accessed:** 2026-06-14 (retrieved via WebSearch result summary of the PMC article)
**Authority rank:** 3 (peer-reviewed application)

**Key Extracted Points:**

1. **Cosine similarity (verbatim form):** `CS(P,C) = P·C / (‖P‖ · ‖C‖)`, the cosine of the angle between
   two signature vectors; the standard metric for the pairwise similarity of mutational signature catalogues,
   value in [0, 1].

---

## Online Sources — De-novo NMF extraction (ONCO-SIG-002 extension, 2026-06-23)

### Lee D.D. & Seung H.S. (2001) — "Algorithms for Non-negative Matrix Factorization" (NIPS 13)

**URL:** https://papers.nips.cc/paper/1861-algorithms-for-non-negative-matrix-factorization
**Supplementary proof guide retrieved (full text, HTML):** https://arxiv.org/html/2501.11341v1
**Accessed:** 2026-06-23 (retrieved via WebFetch of the arXiv HTML proof guide)
**Authority rank:** 1 (peer-reviewed paper)

**Key Extracted Points (verbatim formulas from the retrieved proof guide):**

1. **Euclidean (Frobenius) objective — Theorem 1:** "The Euclidean distance ‖V−WH‖ is nonincreasing under the
   update rules":
   - H update: `H_aμ ← H_aμ · (Wᵀ V)_aμ / (Wᵀ W H)_aμ`
   - W update: `W_ia ← W_ia · (V Hᵀ)_ia / (W H Hᵀ)_ia`
   "The objective remains constant only when W and H reach a stationary point."
2. **Generalized Kullback-Leibler objective — Theorem 2:** "The divergence D(V∥WH) is nonincreasing under the
   update rules":
   - H update: `H_aμ ← H_aμ · Σ_i [W_ia V_iμ /(WH)_iμ] / Σ_k W_ka`
   - W update: `W_ia ← W_ia · Σ_μ [H_aμ V_iμ /(WH)_iμ] / Σ_ν H_aν`
3. **Multiplicative structure / nonnegativity:** both updates are ratios applied to current values, "ensuring
   non-negativity preservation and monotonic convergence toward local optima."

### Non-negative matrix factorization — Wikipedia (citing the Lee & Seung primary)

**URL:** https://en.wikipedia.org/wiki/Non-negative_matrix_factorization
**Accessed:** 2026-06-23 (retrieved via WebFetch) · re-fetched 2026-10-14 (SRC citation audit: supports the claims above)
**Authority rank:** 4 (encyclopedic, citing the Lee & Seung primary)

**Key Extracted Points:**

1. **Frobenius updates (confirming the primary):** `H ← H .* (WᵀV) ./ (WᵀWH)` and `W ← W .* (VHᵀ) ./ (WHHᵀ)`,
   "applied iteratively until W and H converge."
2. **Objective:** `F(W,H) = ‖V − WH‖_F²`; "the multiplicative factors for W and H … are matrices of ones when
   V = WH" — a fixed point at exact factorization; the cost is non-increasing each iteration.
3. **Non-convexity (verbatim):** "current algorithms are sub-optimal in that they only guarantee finding a
   local minimum, rather than a global minimum of the cost function" because NMF is non-convex.

### Alexandrov L.B. et al. (2013) — "Deciphering Signatures of Mutational Processes Operative in Human Cancer", Cell Reports 3(1):246–259

**URL (abstract):** https://pubmed.ncbi.nlm.nih.gov/23318258/
**URL (publisher):** https://www.cell.com/cell-reports/fulltext/S2211-1247(12)00433-0 (DOI 10.1016/j.celrep.2012.12.008)
**Accessed:** 2026-06-23 (abstract retrieved via WebFetch of the PubMed page)
**Authority rank:** 1 (peer-reviewed paper)

**Key Extracted Points:**

1. **NMF / blind-source-separation framing (from abstract):** "By modeling mutational processes as a blind
   source separation problem, we introduce a computational framework" that decomposes catalogs of somatic
   mutations into distinct mutational signatures and their respective contributions (exposures) across samples.
2. **Factor roles:** signatures are the latent sources (W); per-sample contributions are the mixing weights
   (H) — exactly the W (signatures) and H (exposures) factors of NMF for V ≈ WH.

### Alexandrov L.B. et al. (2020) — "The repertoire of mutational signatures in human cancer", Nature 578:94–101 (SigProfiler); COSMIC SBS96

**URL (COSMIC SBS96):** https://cancer.sanger.ac.uk/signatures/sbs/sbs96/
**Accessed:** 2026-06-23 (retrieved via WebFetch + WebSearch summary)
**Authority rank:** 1–2 (peer-reviewed paper / curated database)

**Key Extracted Points:**

1. **96 channels:** single-base substitutions are categorized into 96 SBS mutation types (6 × 4 × 4); matches
   `OncologyAnalyzer.Sbs96ChannelCount = 96` already in the file.
2. **Signature normalization:** each COSMIC SBS signature "is essentially a probability distribution across
   these 96 mutation types"; COSMIC reports signatures as "relative proportions of mutations" — i.e. each
   signature is L1-normalized to sum to 1. SigProfiler signature extraction is NMF-based.

---

## Documented Corner Cases and Failure Modes — De-novo NMF (2026-06-23)

### From Lee & Seung (2001) / Wikipedia

1. **Non-convexity → local minimum:** NMF is non-convex; multiplicative updates converge only to a local
   minimum/stationary point, dependent on initialization. Ground-truth recovery is therefore only guaranteed
   (up to column permutation/scaling) on data actually generated by a nonnegative factorization, and only for
   favourable initialisations. Tests use a fixed seed and planted-truth data.
2. **Fixed point at exact factorization:** when V = WH exactly the multiplicative factors are all-ones, so the
   iterates stop — the solver reconstructs an exactly-factorable V to within tolerance.
3. **Division-by-zero guard:** the denominators (WᵀWH, WHHᵀ) can be zero if a row/column collapses; a small
   epsilon is added to the denominator to avoid 0/0.

### From Alexandrov (2013/2020)

4. **Permutation/scale ambiguity:** NMF factors are identified only up to a permutation of the k components
   and a positive diagonal rescaling between W and H. L1-normalizing the signature columns (W) and absorbing
   the scale into H fixes the scaling ambiguity per the COSMIC convention.

---

## Test Datasets — De-novo NMF (2026-06-23)

### Dataset: Planted-truth small factorization (synthetic, exact)

**Source:** Lee & Seung (2001) fixed-point property (V = W₀H₀ ⇒ exact NMF reconstruction).

| Parameter | Value |
|-----------|-------|
| W₀ (channels × k) | non-negative, k = 2, channels = 4 |
| H₀ (k × samples) | non-negative, samples = 3 |
| V = W₀·H₀ | exactly factorable rank-2 nonnegative matrix |
| Expected reconstruction residual ‖V − WH‖_F | ≈ 0 (within iteration tolerance) |
| Expected recovery | planted signatures up to column permutation & scaling |

### Dataset: SBS-96 planted signatures (synthetic, exact)

**Source:** Alexandrov (2013) 96-channel model; planted W₀ with 96 channels, k = 2.

| Parameter | Value |
|-----------|-------|
| Channels | 96 (SBS-96) |
| k (rank) | 2 |
| Samples | 5 |
| V | W₀·H₀, exactly factorable |
| Expected | low residual; each extracted signature column sums to 1 after L1 normalization |

---

## Assumptions — De-novo NMF (2026-06-23)

1. **ASSUMPTION: Objective = squared Euclidean (Frobenius).** SigProfiler uses a Poisson/KL objective for the
   final extraction, but Lee & Seung give BOTH the Frobenius and KL multiplicative updates with proven monotone
   non-increase (Theorems 1 & 2). This implementation uses the **Frobenius** objective (Theorem 1) — a faithful,
   citable NMF with the clean monotone-non-increase property used for verification. The KL/Poisson variant was
   documented as a not-implemented refinement on that date; it is implemented since (`NmfObjective.KullbackLeibler`) and is the default of `SelectRank`. Both are nonnegative factorisations of the same V ≈ WH model; the
   choice invents no constant.
2. **ASSUMPTION: Deterministic seeded initialisation.** Lee & Seung do not prescribe an initialisation;
   nonnegative random initialisation is standard. A fixed RNG seed is used so results are reproducible (mirrors
   the repo's existing `DefaultBootstrapSeed = 42` convention).

---

## Recommendations for Test Coverage — De-novo NMF (2026-06-23)

1. **MUST Test:** Exactly-factorable V = W₀·H₀ reconstructs with residual ‖V−WH‖_F ≈ 0 (within tolerance). —
   Evidence: Lee & Seung fixed-point property; Wikipedia "matrices of ones when V = WH".
2. **MUST Test:** Planted signatures recovered up to column permutation and positive scaling (cosine ≈ 1 after
   matching columns). — Evidence: Alexandrov (2013) blind-source-separation; NMF permutation/scale ambiguity.
3. **MUST Test:** Nonnegativity of W and H, and L1 column-normalization invariant (each signature sums to 1).
   — Evidence: Lee & Seung nonnegativity preservation; COSMIC "probability distribution across the 96 types".
4. **MUST Test:** Objective ‖V−WH‖_F² is monotonically non-increasing across iterations. — Evidence: Lee &
   Seung Theorem 1.
5. **SHOULD Test:** Reconstruction W·H approximates V; exposures absorb the scale removed by normalization. —
   Rationale: V ≈ WH model.
6. **SHOULD Test:** Input validation (null catalog, empty, ragged rows, k ≤ 0, k > channels, negative entries,
   maxIterations ≤ 0). — Rationale: documented failure modes / robustness.
7. **COULD Test:** Determinism — same seed ⇒ identical factors on repeated runs. — Rationale: reproducibility.

---

## Documented Corner Cases and Failure Modes

### From MutationalPatterns / NNLS (Lawson-Hanson)

1. **Zero observed catalog (d = 0):** the only minimiser of ‖S·x‖² with x ≥ 0 is x = 0 (all exposures 0);
   the reconstruction is the zero vector.
2. **Reconstruction-similarity gate:** cosine similarity < 0.95 between original and reconstructed profile
   signals unmeasured mutational processes (a quality warning, not an error).

### From the cosine-similarity definition

1. **Zero vector:** cosine similarity is undefined when either vector has zero norm (division by 0); a
   zero-norm input has no direction. Callers must treat a zero observed catalog as a degenerate case.
2. **Identical vectors:** cosine similarity = 1 exactly (parallel vectors).
3. **Orthogonal (disjoint support) vectors:** dot product 0 → cosine similarity 0.

---

## Test Datasets

### Dataset: Cosine similarity worked values (hand-derived from the MutationalPatterns / iMutSig formula)

**Source:** Blokzijl et al. (2018), formula simAB = ΣAB / (√ΣA² · √ΣB²); iMutSig CS(P,C) = P·C/(‖P‖‖C‖).

| Parameter | Value |
|-----------|-------|
| A = [1,2,3], B = [1,2,3] (identical) | sim = 14 / (√14 · √14) = 1.0 |
| A = [1,0], B = [0,1] (orthogonal) | sim = 0 / (1·1) = 0.0 |
| A = [1,1], B = [1,0] | sim = 1 / (√2 · 1) = 0.70710678118654752 |
| A = [3,4], B = [3,4] scaled B=[6,8] | sim = 50 / (5·10) = 1.0 (scale-invariant) |

### Dataset: NNLS decomposition worked values (hand-derived from min ‖Sx−d‖², x≥0)

**Source:** MutationalPatterns NNLS formula; Lawson-Hanson active-set algorithm.

| Parameter | Value |
|-----------|-------|
| S = [[1,0],[0,1]] (identity), d = [3,5] | x = [3,5]; reconstruction [3,5]; residual 0; cos(d,recon)=1 |
| S = [[1,1],[0,1]], d = [0,1] (unconstrained x₁=−1 negative) | NNLS x = [0, 0.5]; reconstruction [0.5,0.5] |
| S = [[1,0],[0,1]], d = [0,0] | x = [0,0]; reconstruction [0,0] |
| Normalised exposures of x=[3,5] (deconstructSigs proportions) | [0.375, 0.625] |

Derivation of the constraint-binding case S=[[1,1],[0,1]], d=[0,1]:
unconstrained normal equations SᵀS x = Sᵀd give [[1,1],[1,2]]x = [0,1] ⇒ x=[−1, 1]; x₁<0 so signature 1 is
clamped to 0; refit signature 2 alone: x₂ = (s₂·d)/(s₂·s₂) = ([1,1]·[0,1]) / ([1,1]·[1,1]) = 1/2 = 0.5.
NNLS solution = [0, 0.5].

---

## Assumptions

1. **ASSUMPTION: Exposure normalisation to proportions.** deconstructSigs "normalizes weights between 0 and
   1." Two normalisations are common: dividing by the sum of weights (proportions that sum to 1) and dividing
   by total mutations. We expose the raw NNLS exposures (counts) AND a proportion form = exposures / Σexposures
   (sums to 1 when Σ > 0, all-zero when Σ = 0). This is a presentation form; it does not change the fitted
   exposures, which are source-defined by the NNLS minimiser.
2. **ASSUMPTION: Cosine similarity of a zero vector.** No source defines cosine similarity for a zero-norm
   vector (division by 0). We return 0.0 for the pair when either norm is 0 (no shared direction / no signal),
   and document it; this only affects the degenerate empty-catalog case.

---

## Recommendations for Test Coverage

1. **MUST Test:** cosine similarity of identical, orthogonal, and the [1,1]/[1,0] (= 1/√2) vectors against
   exact hand-derived values; scale invariance. — Evidence: MutationalPatterns / iMutSig formula.
2. **MUST Test:** NNLS recovers exact exposures for an identity/orthonormal signature matrix; clamps a
   would-be-negative coefficient to 0 and refits (S=[[1,1],[0,1]], d=[0,1] ⇒ [0,0.5]); non-negativity of all
   exposures. — Evidence: MutationalPatterns NNLS formula; Lawson-Hanson algorithm.
3. **MUST Test:** reconstruction = S·x and reconstruction cosine = 1 for an exactly representable catalog;
   normalised exposures sum to 1 and equal the hand-derived proportions. — Evidence: deconstructSigs R=S·W.
4. **SHOULD Test:** zero catalog ⇒ all exposures 0, reconstruction 0; dimension-mismatch and null inputs
   throw. — Rationale: documented degenerate / failure modes.
5. **COULD Test:** invariant that residual SSE of the NNLS fit ≤ the SSE of the all-zero fit. — Rationale:
   NNLS is a minimiser, so it cannot be worse than x=0.

---

## References

1. Blokzijl F, Janssen R, van Boxtel R, Cuppen E (2018). MutationalPatterns: comprehensive genome-wide
   analysis of mutational processes. Genome Medicine 10:33. https://pmc.ncbi.nlm.nih.gov/articles/PMC5922316/
2. Rosenthal R, McGranahan N, Herrero J, Taylor BS, Swanton C (2016). deconstructSigs: delineating
   mutational processes in single tumors distinguishes DNA repair deficiencies and patterns of carcinoma
   evolution. Genome Biology 17:31. https://pmc.ncbi.nlm.nih.gov/articles/PMC4762164/
3. Lawson CL, Hanson RJ (1974). Solving Least Squares Problems. Prentice-Hall, Ch. 23 (active-set NNLS), via
   https://en.wikipedia.org/wiki/Non-negative_least_squares
4. Pan W, Wang X (2020). iMutSig: a web application to identify the most similar mutational signature using
   shiny. https://pmc.ncbi.nlm.nih.gov/articles/PMC7702159/
5. Lee DD, Seung HS (2001). Algorithms for Non-negative Matrix Factorization. Advances in Neural Information
   Processing Systems 13 (NIPS 2000). https://papers.nips.cc/paper/1861-algorithms-for-non-negative-matrix-factorization
   (supplementary proof guide: https://arxiv.org/html/2501.11341v1)
6. Non-negative matrix factorization. Wikipedia. https://en.wikipedia.org/wiki/Non-negative_matrix_factorization
7. Alexandrov LB, Nik-Zainal S, Wedge DC, Campbell PJ, Stratton MR (2013). Deciphering Signatures of Mutational
   Processes Operative in Human Cancer. Cell Reports 3(1):246–259. https://doi.org/10.1016/j.celrep.2012.12.008
8. Alexandrov LB et al. (2020). The repertoire of mutational signatures in human cancer. Nature 578:94–101.
   https://doi.org/10.1038/s41586-020-1943-3 ; COSMIC SBS96: https://cancer.sanger.ac.uk/signatures/sbs/sbs96/

---

## Online Sources — ONCO-SIG-002 enhancement: rank selection + KL/Poisson objective + reference matching (2026-06-23)

### Lee & Seung (2001) — KL (divergence/Poisson) multiplicative updates (Theorem 2)

**Retrieved (full text, HTML proof guide):** https://arxiv.org/html/2501.11341v1
**Primary PDF:** https://proceedings.neurips.cc/paper/2000/file/f9d1152547c0bde01830b7e8bd60024c-Paper.pdf
**Accessed:** 2026-06-23 (WebFetch of both; formulas extracted verbatim)
**Authority rank:** 1

**Key Extracted Points (verbatim):**

1. **KL (divergence) objective:** `D(V‖WH) = Σ_{ij} ( V_ij log(V_ij/(WH)_ij) − V_ij + (WH)_ij )`. This is the
   generalized KL divergence; it is the Poisson negative-log-likelihood up to a V-only constant — the objective
   SigProfiler uses for mutational-signature extraction.
2. **KL update for H (Theorem 2):** `H_aμ ← H_aμ · ( Σ_i W_ia V_iμ/(WH)_iμ ) / ( Σ_k W_ka )`.
3. **KL update for W (Theorem 2):** `W_ia ← W_ia · ( Σ_μ H_aμ V_iμ/(WH)_iμ ) / ( Σ_v H_av )`.
4. **Monotonicity:** "Both update sequences guarantee nonincreasing cost functions at each iteration" — so
   D(V‖WH) is monotone non-increasing under the KL updates (verification handle).

### Brunet, Tamayo, Golub & Mesirov (2004) — consensus clustering & cophenetic correlation (PNAS 101(12):4164)

**Primary:** https://www.pnas.org/doi/10.1073/pnas.0308531101 (PMC https://pmc.ncbi.nlm.nih.gov/articles/PMC384712/ — gated)
**Definitions retrieved verbatim from reference implementations citing Brunet (2004):**
https://nimfa.biolab.si/nimfa.models.nmf.html ; https://search.r-project.org/CRAN/refmans/NMF/html/cophcor.html
**Accessed:** 2026-06-23 (WebFetch)
**Authority rank:** 1 (paper) + 3 (impl docs for verbatim text)

**Key Extracted Points (verbatim):**

1. **Connectivity matrix:** "entry C_ij is 1 iff sample i and sample j belong to the same cluster, 0 otherwise.
   Sample assignment is determined by its largest metagene expression value." (cluster = argmax over the k
   exposure rows of that sample's H column.)
2. **Consensus matrix:** "the mean connectivity matrix across multiple runs of the factorization", used to
   "measure the stability of the clusters obtained by NMF."
3. **Cophenetic correlation coefficient:** the "Pearson correlation between the samples' distances induced by
   the consensus matrix (seen as a similarity matrix) and their cophenetic distances from a hierarchical
   clustering" (average linkage). "In a perfect consensus matrix, the coefficient equals 1."
4. **Rank-selection rule:** "Select the first rank, where the magnitude of the cophenetic correlation
   coefficient begins to fall."

### Alexandrov 2013 / SigProfilerExtractor (Islam et al. 2022) — stability (silhouette) + cosine matching

**URL:** https://www.cell.com/cell-reports/fulltext/S2211-1247(12)00433-0 ; https://github.com/AlexandrovLab/SigProfilerExtractor ;
https://www.cell.com/cell-genomics/fulltext/S2666-979X(22)00124-0
**Accessed:** 2026-06-23 (WebSearch summaries + WebFetch of the GitHub page)
**Authority rank:** 1 (paper) + 3 (reference implementation)

**Key Extracted Points (verbatim where quoted):**

1. **Stability via silhouette:** "stability is calculated for each signature by computing the silhouette value
   of the cluster corresponding to that signature"; partition clustering of the replicate factorizations is
   evaluated "in silhouette values."
2. **Selection rule:** "solutions stable if signatures have an average stability above 0.80 with no individual
   signature having stability below 0.20"; defaults `stability=0.8`, `min_stability=0.2`. "Model selection …
   based on each solution's stability and its reconstruction of the original data."
3. **Cosine matching:** "SigProfilerExtractor implements the Hungarian algorithm to pair consensus vectors from
   two matrices; the Hungarian algorithm maximizes the total cosine similarities of all paired vectors between
   two matrices." De-novo signatures are matched/decomposed to COSMIC references by cosine similarity.

### Rousseeuw (1987) — silhouette width definition

**URL:** https://doi.org/10.1016/0377-0427(87)90125-7
**Accessed:** 2026-06-23 (citation for the silhouette formula s(i) = (b−a)/max(a,b))
**Authority rank:** 1

**Key Extracted Points:** silhouette s(i) = (b(i) − a(i)) / max(a(i), b(i)), where a(i) is the mean
intra-cluster distance and b(i) the lowest mean distance to any other cluster; s ∈ [−1, 1].

---

## Documented Corner Cases — ONCO-SIG-002 enhancement (2026-06-23)

1. **Rank 1 cophenetic = 1 trivially:** with k = 1 every sample is in the single cluster, so every connectivity
   matrix is all-ones, the consensus is all-ones, and cophenetic correlation = 1 by construction (Brunet 2004).
   Rank 1 is therefore uninformative for stability-based selection.
2. **KL with zero entries:** `V_ij = 0` contributes `lim x→0 x log x = 0` to D; `(WH)_ij` must be floored to
   avoid log(·/0). `V_ij = 0` still adds `(WH)_ij` to D.
3. **Single candidate rank:** automatic selection over a range [kMin,kMax] degenerates to that rank.
4. **Cosine scale/permutation invariance:** matching a positively-scaled or channel-permuted copy of a
   reference returns cosine 1.0 to that reference (cosine is scale-invariant).

---

## Test Datasets — ONCO-SIG-002 enhancement (2026-06-23)

### Dataset: Planted-truth k0 = 2 (KL recovery + rank selection)

**Source:** Alexandrov (2013) blind-source-separation framing; V = W₀·H₀.

| Parameter | Value |
|-----------|-------|
| Channels | 4 |
| True signatures W₀ (L1) | s1 = [0.70,0.10,0.10,0.10], s2 = [0.10,0.10,0.70,0.10] |
| Samples | 6 (3 dominated by s1, 3 by s2, with mild mixing) |
| True rank k0 | 2 |
| Expected | KL recovers s1,s2 with cosine ≈ 1 (after matching); auto-rank reports per-k stability+error and selects k = 2 |

### Dataset: Cosine reference-matching cases

**Source:** cosine scale-invariance (Blokzijl 2018); SigProfiler cosine matching.

| Parameter | Value |
|-----------|-------|
| references | refA = [0.7,0.1,0.1,0.1], refB = [0.1,0.1,0.7,0.1] |
| query = 5·refA (scaled) | best match = refA, cosine = 1.0 |
| query = refB | best match to refA has low cosine (< 0.5), best overall = refB cosine = 1.0 |

---

## Assumptions — ONCO-SIG-002 enhancement (2026-06-23)

1. **ASSUMPTION: consensus clustering = argmax over H columns + average-linkage cophenetic distance.** Taken
   verbatim from the nimfa / renozao-NMF reference implementations of Brunet (2004) (PNAS PMC full text gated).
   Authority rank 3, consistent across both implementations.
2. **ASSUMPTION: per-signature stability = average silhouette width (cosine distance) of the run-signatures
   clustered to that consensus signature.** SigProfiler states "silhouette value of the cluster corresponding
   to that signature"; the silhouette is the standard Rousseeuw (1987) definition; cosine distance = 1 − cosine
   similarity is the signature-space metric used throughout this class.
3. **ASSUMPTION (superseded for the opt-in mode, see "Review 2026-12 WP6"): matching = greedy best-cosine per extracted signature** (label each with its single closest
   reference + the cosine), the per-signature reduction of SigProfiler's global Hungarian assignment, which is
   exactly the "label each extracted signature with its closest reference and the cosine" contract requested.

---

## Recommendations for Test Coverage — ONCO-SIG-002 enhancement (2026-06-23)

1. **MUST:** KL update monotonically decreases D(V‖WH) each iteration — Lee & Seung (2001) Theorem 2.
2. **MUST:** KL extraction recovers planted s1/s2 (cosine ≈ 1 after matching) on k0 = 2 data — Alexandrov 2013.
3. **MUST:** auto rank selection picks k0 = 2 and reports per-k stability + reconstruction error — Brunet 2004 +
   Alexandrov 2013/SigProfiler.
4. **MUST:** cophenetic = 1.0 at rank 1 (all-ones consensus) — Brunet 2004.
5. **MUST:** cosine matching maps scaled/permuted reference to itself (cosine = 1.0) and unrelated to low cosine
   — cosine scale-invariance; SigProfiler.
6. **SHOULD:** determinism (same fixed seed-sequence ⇒ identical KL result, identical selection report).
7. **SHOULD:** validation (null/empty/ragged/negative; rank/k-range; runs < 1; empty reference) throws.

---

## Online Sources — NNLS reference re-validation (campaign 2026-09, batch B23)

### Lawson & Hanson Algorithm NNLS — reference Fortran (`NNLS`, `H12`, `G1`) and SciPy C translation

**URLs (opened 2026-09-28):** https://raw.githubusercontent.com/scipy/scipy/v1.5.0/scipy/optimize/__nnls/nnls.f ;
https://raw.githubusercontent.com/scipy/scipy/v1.17.1/scipy/optimize/__nnls.c ; installed
`scipy/optimize/_nnls.py` (SciPy 1.17.1). (netlib.org/lawson-hanson is blocked by the proxy.)
**Authority rank:** 1 (the authors' published code, SIAM 1995 reprint) / 2 (SciPy reference implementation)

**Key Extracted Points:**

1. The dual vector w = Aᵀ(b − Ax) is tested with a **sign test** — `IF (WMAX .le. ZERO) go to 350` — there is no
   absolute tolerance; the solution is therefore positively homogeneous in b.
2. A candidate column j is admitted only if it is numerically independent of the passive columns
   (`DIFF(UNORM+ABS(A(NPP1,J))*FACTOR, UNORM) > 0`, FACTOR = 0.01) **and** its proposed coefficient
   `ZTEST = ZZ(NPP1)/A(NPP1,J) > 0`; otherwise `W(J)=0` and the next candidate is tried.
3. Passive-set LS subproblems use an updated Householder QR (H12) with Givens (G1/G2) down-dates when an
   index leaves P — never the normal equations. The main loop stops when |P| = m or Z = ∅.
4. Iteration limit ITMAX = 3·N (secondary loop); on overflow MODE = 3. `scipy.optimize.nnls` raises
   `RuntimeError("Maximum number of iterations reached.")` and rejects non-finite A/b via `np.asarray_chkfinite`.
5. Docstring worked examples: A=[[1,0],[1,0],[0,1]], b=[2,1,1] → x=[1.5, 1], rnorm=0.7071067811865476;
   b=[−1,−1,−1] → x=[0,0], rnorm=1.7320508075688772.

### MutationalPatterns / SigProfilerAssignment reference code

**URLs (opened 2026-09-28):** https://raw.githubusercontent.com/UMCUGenetics/MutationalPatterns/master/R/fit_to_signatures.R ,
`.../R/cos_sim.R`; https://raw.githubusercontent.com/AlexandrovLab/SigProfilerAssignment/main/SigProfilerAssignment/decompose_subroutines.py ;
COSMIC reference `SigProfilerAssignment/data/Reference_Signatures/GRCh37/COSMIC_v3.4_SBS_GRCh37.txt` (86 × 96, md5 67be571dc89d8e173843396fb20b2218).

1. `fit_to_signatures` solves each sample with `pracma::lsqnonneg(signatures, y)` over **all** supplied signatures
   and reconstructs `signatures %*% x` (confirms NNLS model + reconstruction).
2. `cos_sim(x, y) = x·y / (√(x·x)·√(y·y))` (MutationalPatterns; NaN for a zero vector).
   SigProfilerAssignment `cos_sim` returns **0.0** when either vector sums to 0 — the convention adopted here.

### Independent cross-check (numbers, 2026-09-28)

| Case | scipy.optimize.nnls | FitSignatures (after fix) | Former solver |
|------|---------------------|---------------------------|---------------|
| docstring A,b=[2,1,1] | x=[1.5,1], rnorm 0.70710678 | identical | identical |
| I₂, d=[3e-13,5e-13] | x=[3e-13,5e-13] | identical | **x=[0,0]** (absolute 1e-12 dual tolerance) |
| COSMIC v3.4 (86 sigs), d = Poisson(300·SBS1+800·SBS5+200·SBS32; numpy default_rng(7)), total 1345 | 38 non-zero exposures, rnorm 21.901597834456467, cos 0.9953491259911486 | max rel. diff 1e-14 | agrees |
| same d × 1e6 | exposures × 1e6, rnorm 21901597.83445645 | agrees, < 0.1 s | **did not terminate in 90 s** (add/drop cycling) |
| same d × 1e-12 | exposures × 1e-12 | agrees | wrong support (SBS3/SBS5 dropped) |
| 500 random COSMIC-subset refits, totals 10…10⁷ | — | max rel. exposure diff 8.0e-15, max rel. rnorm excess 7.8e-14 | — |
| duplicate column [s0,s0,s1], b=[2,1,1] | x=[1.5,0,1] | identical | — |

---
## Change History

- **2026-06-14**: Initial documentation (NNLS refitting).
- **2026-06-23**: Added de-novo NMF signature extraction (Lee & Seung Frobenius MU rules; Alexandrov NMF
  framing; COSMIC L1 signature normalization) for the ONCO-SIG-002 extension.
- **2026-06-23**: Added ONCO-SIG-002 enhancement evidence — Lee & Seung KL/Poisson Theorem 2 updates, Brunet
  (2004) consensus/cophenetic rank selection, Alexandrov 2013 / SigProfiler silhouette stability + cosine
  reference matching (closing all three LIMITATIONS clauses).
- **2026-09-28 (campaign 2026-09, B23)**: NNLS solver replaced by a faithful port of the Lawson-Hanson reference
  Fortran (sign test, independence + ztest safeguards, Householder/Givens QR, ITMAX = 3k); non-finite input
  rejected. Cross-checked against scipy.optimize.nnls (docstring examples, full COSMIC v3.4 refit, 500 random refits).


---

## Review 2026-12 (B23, WP6) - sources opened and reference numbers

- **A1-17 deconstructSigs 1.9.0** (`codeload.github.com/raerose01/deconstructSigs/tar.gz/master`, `DESCRIPTION` Version 1.9.0,
  GPL >= 2): `R/normalize.data.R` (`getTriContextFraction`, `norm.it`), `R/whichSignatures.R` (`tri.counts.method`
  passed to `getTriContextFraction`; DBS references forced to `default`), `data/tri.counts.exome.rda`,
  `data/tri.counts.genome.rda` (32 pyrimidine-centred trinucleotides; sums 51 117 131 and 2 861 326 455). The
  package itself does not install (BSgenome dependency), so R 4.3 `source()`d the real `normalize.data.R` and `load()`ed the real `.rda`.
  Oracle: Poisson catalogs (`set.seed(11)`), five methods and a custom data-frame ratio; C# agrees to 1e-15.
- **A1-22 SigProfilerExtractor 1.6.1** `subroutines.py::evaluation` (smaller set as rows, `cdist(..., "cosine")`,
  `linear_sum_assignment`) and `pairwise_cluster_raw`; oracle: scipy on 12 random e x r cases (1..5 x 1..6), identical pairing, cosine <= 1e-12.
- **A1-20 SigProfilerExtractor 1.6.1** `subroutines.py::stabVsRError` lines 1804-1899 executed verbatim: the no-stable
  branch (`except:` sets `highest_stable_idx = index[0]`, keeps all rows) can return a rank below the candidate range,
  and the walk (`list_of_idx_over_thresh_hold[strating_idx - 1]`) raises IndexError after wrapping negative indices.
- **A1-27 / A1-28:** numpy `corrcoef` and scipy `ranksums`/`rankdata`: canonical `StatisticsHelper.PearsonCorrelation` and `AverageRanks` (landed by B19; B23's
  identical-purpose copies were dropped on merge, the oracle tests kept).
- **A1-16 deconstructSigs 1.9.0** (https://github.com/raerose01/deconstructSigs master, codeload tarball; the raw path of `getTriContextFraction.R`
  is 404, the function lives in `R/normalize.data.R`): opened `R/whichSignatures.R`, `R/internal.scripts.R` (`getError`, `findSeed`,
  `updateW_GR`), `R/golden_section_search.R`, `R/normalize.data.R`. The earlier "intentionally simplified / not reproduced" statement was
  wrong in the sense that the source is obtainable; `FitSignaturesGreedy` is a statement-by-statement port. R 4.3 `Rscript` sourcing the
  real files and loading `data/signatures.cosmic.rda`, `tri.counts.{exome,genome}.rda` produced 249 oracle fits (set.seed 20260723;
  weights, unknown, tumor stored in `TestData/Oncology/deconstructsigs_whichsignatures_oracle.tsv`, signatures in
  `deconstructsigs_signatures_cosmic_v2.tsv`). Reproduced to 1e-9 once R `sum()` (long double accumulation) was emulated: without it 99 of
  252 test cases diverged by up to ~1e-6 (the golden-section search compares last-bit differences on a flat valley). R BLAS is netlib
  reference 3.12 (sequential dot products), matching the plain-double product loop.

---

## Review 2026-12 (B23, NMF part, F3-F9) - sources opened and reference numbers

- **scikit-learn 1.10** `non_negative_factorization(solver="mu")`: Frobenius and KL updates from identical initial factors, 200 iterations, 96-channel Poisson matrix:
  signatures <= 4.7e-16, exposures <= 1.8e-15 relative. Locked 8x6 objectives: Frobenius 4.584169819009819, KL 0.3138916936993923.
- **SigProfilerExtractor 1.6.1** (`pnmf`, `reclustering`, `cluster_converge_*`, `silhouette_stability`, `stabVsRError`) and **SigProfilerAssignment 1.1.6** `fit_signatures_pool`:
  the rank-selection procedure of `SelectRank`. This replaces assumptions 1-2 of the 2026-06-23 enhancement section for the selection itself; the consensus / cophenetic
  coefficient (Brunet 2004) stays as a diagnostic. Component oracles: scipy `linear_sum_assignment` (300 cases), scikit-learn silhouettes (100), scipy `ranksums` (200).
- **R `hclust.f` / `cor`**: UPGMA tie order and the cophenetic correlation, <= 6e-14 against `Rscript` on 394 tied matrices.
- **MutationalPatterns** `rename_nmf_signatures`: the nearest-reference semantics of `MatchToReferenceSignatures`.
- **COSMIC licence** (https://cancer.sanger.ac.uk/cosmic/license, read 2026-12-23): commercial use of COSMIC data requires a licence, so the reference signatures are not bundled.

---

## Review 2026-12 (B23, WP14) - NumPy streams and the GMM cutoff

- **SigProfilerExtractor 1.6.1** `sigpro.py` (seed tree: noise `(0, r)`, W/H `(1 + rank index, r)`, clustering `(1 + ranks + rank index, restart)`, GMM state
  `SeedSequence(seed).generate_state(1)[0]`) and `subroutines.py` (`prepare_replicate`, `BootstrapCancerGenomes`, `cluster_converge_innerloop`). The reference functions
  were executed for 1900 random settings: resampled counts, W, H and start centroids are identical; normalised matrices differ by at most 2.6e-15 relative.
- **scikit-learn 1.10.0** `_kmeans.py`, `_k_means_lloyd.pyx`, `_gaussian_mixture.py`, `_base.py`: 4000 random total vectors (2 to 1500 samples, ties, hypermutators, log-normal,
  grids), each with a random `random_state`: k-means labels, mixture labels and `get_normalization_cutoff` identical in every case. The former start (optimal two-means
  split) and label step differed from scikit-learn in 530 of these 4000 cutoffs, e.g. totals {2000, 2000, 3600, 3600}: 4400 against 3600 or 2000.
- The cutoff depends on the random state: totals {2424, 3000, 2388, 8392, 6668, 340, 656, 2588, 2124, 3536, 3544} give 3855 (state 0) or 2713 (state 1) in scikit-learn.

---

## Review 2026-12 (B23, WP21) - the solutions of SelectRank

- **SigProfilerExtractor 1.6.1** `sigpro.py`: `check_input_samples` (samples without mutations are removed), lines 887-888 (`startProcess`, `endProcess` = minimum of the request and the number of
  samples), 1040-1080 (refit, order by total mutations, `minimum_stabilities`), 1178 (solution of the chosen rank); `subroutines.py`: `check_matrix_normalization`, `decipher_signatures`
  (cluster silhouettes rounded to 3 decimals), `calculate_similarities`, `export_information` (`All_solutions_stat.csv`), `stabVsRError`. **SigProfilerAssignment 1.1.6** `single_sample.py` `fit_signatures_pool`.
- `sigProfilerExtractor()` was executed as a whole on random matrices (5 to 14 channels, 1 to 12 samples, 2 to 5 replicates, ranks 1 to 5) with NumPy 2.5.3, SciPy 1.18.1, scikit-learn 1.10.0 and
  pandas 3.0.5. Replaced: PyTorch (the factors come from a NumPy implementation of the Kullback-Leibler updates and are given to both sides), process pools (serial), plots, and packages that a
  matrix input does not use. So the factorisation itself is not part of this comparison.
- Result: 900 cases, 1735 ranks: samples kept, ranks evaluated, the last replicate matrix of each case (1e-13 relative), 27 371 exposures, stabilities, 9911 `L2_Norm_%` values, `Matrix Frobenius%`, 152 p-values and the selected rank
  are equal, signatures within 2.3e-16. 383 of them have samples without mutations, 323 a range above the number of samples, 359 a manual cutoff. In 274 cases no rank is stable; there the library returns
  the smallest rank (declared deviation). In 69 ranks two signatures have the same number of mutations and were compared without regard to their order. 48 cases are stored.
- `check_matrix_normalization` accepts "5000" and 5000 and rejects 0, -5, 5000.0, "05", "GMM", True and None. A matrix without mutations ends in an `IndexError`. `log2` with a sample total below 1
  gives negative cells to the NMF. One replicate works for one sample (rank 1 only) and raises a `ValueError` at rank 2.
- `fit_signatures_pool` on ten exposures of 0.6 returns -3 and nine times 1: the largest exposure takes up the rounding difference. In 20 000 random samples of Poisson counts with 3 to 8 signatures no
  exposure was negative.
- The former library kept samples without mutations and evaluated ranks above the number of samples: ranks 1 to 6 on four samples of which one is empty gave a median L2 error of 57.389 at rank 1 instead of 60.17.

---

## Review 2026-12 (B23, WP27) - exome and stability-drop rules, standard errors, fit of the replicates

- **SigProfilerExtractor 1.6.1** `subroutines.py`: `stabVsRError` (`sequence == "exome"` compares the rank-sum p-value with 1.0 instead of 0.05; `allow_stability_drop=True` keeps the stable ranks with
  a lower average stability as candidates), `reclustering` (`scipy.stats.sem(..., ddof=1)` of the members of a cluster, for signatures and activities), `denormalize_samples` (H scaled to the sample totals of
  the replicate, whole numbers), `replicate_diagnostics` and `calculate_similarities` (values rounded per sample, infinite divergence replaced by 1000, pandas `mean` over the samples),
  `export_information` (`*_Signatures_SEM_Error.txt`, `*_NMF_Activities_SEM_Error.txt`, `*_NMF_Convergence_Information.txt`). All of them are results of the analysis, none only describes the run of the program.
- `sigProfilerExtractor()` was executed on random matrices as in WP21, now with the factors H and four calls of `stabVsRError` per run (both options off and on). For ten cases the whole program was also run with
  `exome` and `allow_stability_drop` set: same rank and same p-values as the four calls.
- Result for 1 200 further cases (2 081 ranks, 232 of them with 8 or more signatures): the replicate matrices are equal to the last bit; samples, ranks, 49 071 exposures, stabilities, 12 667 `L2_Norm_%`, 166 p-values and
  the selected rank are equal; signatures within 2.3e-16; 114 021 standard errors and 50 323 values of the replicate fits within 1e-15; 2 666 rank choices equal (cases without a stable rank and two choices in which the
  reference raises are not compared). `exome=True` changes the selected rank in 10 cases, the stability drop in 3. 57 cases are stored.
- `stabVsRError` alone, executed on random tables of stabilities and sample errors with random thresholds: 19 518 choices over the four settings (6 000 tables), rank and p-values equal to `ChooseRank`.
- `np.mean` adds eight and more numbers in another order than from left to right. For ranks from 8 on this gives another average stability in 105 of 232 ranks before rounding; after the rounding to two decimals it
  is rare. Case 10191 is one: 0.29, against 0.30 from left to right.
- **SciPy 1.18.1** `rectangular_lsap.cpp` (Crouse 2016, https://doi.org/10.1109/TAES.2016.140952): the column loop starts with the last column and prefers a free column among equal path lengths. On 40 000 cost matrices of
  1 to 8 rows and columns, three quarters of them with ties, the port returns SciPy's assignment every time; the former solver returned another assignment of equal cost for 6 989.
- **MutationalPatterns** `rename_nmf_signatures`, executed: the first of several references with the same cosine gives the name.
- **deconstructSigs 1.9.0** `whichSignatures.R`, the lines from `weights <- w/sum(w)` to `unknown <- 1 - sum(weights)`, executed for weights that sum to 0.42 and 0.4: the cutoff of 0.06 applies to the weights divided by
  their sum, also when the sum is below 1: (0.3, 0.02, 0.1) gives 0.714, 0, 0.238; (0.3, 0.024, 0.076) gives 0.75, 0.06, 0.19.

## Review 2026-12 (B23, WP31) - fit of the samples, clustering of the consensus matrix, trinucleotide counts

- **SigProfilerExtractor 1.6.1** `subroutines.py`: `calculate_similarities` (total mutations, cosine, L1, L1 %, L2, L2 %, divergence and correlation of every sample; the percentages are computed from the norm rounded to 3
  decimals; an infinite divergence becomes 1000), written to `*_Samples_stats.txt` by `export_information`; `stabVsRError` derives ten columns per rank from it (`Mean Sample L1%` to `Minimum Correlation`; the two
  columns called mean are medians).
- `sigProfilerExtractor()` was executed again on random matrices of WP27 (1 050 cases, 1 774 ranks) and now all eight values of every sample and the ten values of every rank are compared: 86 592 and 17 740 values, all
  equal to the last bit. The 41 314 values of the replicate fits are equal to the last bit as well since their means are added in NumPy's order. The other results of WP27 are unchanged. 57 cases (111 ranks) are stored.
- `calculate_similarities` and `stabVsRError` alone, executed on 3 000 random pairs of matrices with constant, empty and negative reconstructions: 294 511 of 294 512 sample values and 29 999 of 30 000 summary values
  equal, 8 636 of them undefined and 10 355 divergences of 1000. The exception is a correlation of exactly −0.1375, for which SciPy returns −0.13749999999999996 and rounds to −0.137; the library gives −0.138.
- `cos_sim` executed on the limits of the number range: NaN for a NaN or infinite component and for (1e200, 1e200) with itself, 0.0 for (1e200, 0) with (1, 0) and for a zero vector with anything, 1.0 for components of
  1e150. For vectors whose squares underflow it returns NaN or infinity; the library returns 0.0.
- **R 4.3.3** `hclust(method = "average")`, `cophenetic`, `cor` on 4 678 consensus matrices (1 680 from the replicates of the cases above, 2 998 random ones of 4 to 40 samples and 2 to 100 runs; 4 641 have equal distances):
  the cophenetic correlation of the library is within 1.4e-14 of R in all of them. `HierarchicalClustering.AverageLinkage` of the Infrastructure library, which joins other pairs first when distances are equal, gives another
  value for 1 099 matrices (106 of the 1 680 from replicates), by 0.005 or more for 474, at most by 0.095. It can therefore not replace the present code without a change of results.
- **Trinucleotide counts.** Counted from the UCSC file `hg19.2bit` (md5 bcdbfbe9da62f19bee88b74dabef8cd3) over chr1 to chr22, chrX and chrY, both strands folded to the pyrimidine: all 32 counts are equal to
  `GenomeTrinucleotideCounts` (sum 2 861 326 455). `context_counts_GRCh37_96.csv` of SigProfilerMatrixGenerator 1.6.0 sums to 2 858 656 777: it counts a trinucleotide only when the two bases around it are known too and has
  no counts for the pseudoautosomal regions of chrY (with these two rules hg19 gives its numbers for 31 of 32 trinucleotides, the other differs by 1). Its shares differ from the table by −0.12 % (CCG) to +0.03 % (TTA).
  `context_counts_GRCh37_96_exome.csv` belongs to another definition of the exome: sum 54 376 443 against 51 117 131, shares −7.4 % (TTA) to +4.4 % (TCG). The factors genome/exome would change by −4.5 % (TCG) to
  +7.8 % (TTA) relative to their mean.

## Review 2026-12 (B23, WP32) - decomposition into reference signatures, penalised refit, start values, correlation distance

- **SigProfilerAssignment 1.1.6** `decomposition.py` `spa_analyze`, `decompose_subroutines.py` `signature_decomposition`, `make_final_solution`, `process_sample`, `single_sample.py` `add_signatures`,
  `remove_all_single_signatures`, `add_remove_signatures`, `roundConserveSum`, `add_connected_sigs`; **SigProfilerExtractor 1.6.1** `sigpro.py` calls `spa_analyze` with `decompose_fit_option=True`,
  `denovo_refit_option=True`, the first refit has `initial_remove_penalty=0`, and the decomposition has the fixed penalties 0.05 and 0.01.
- `spa_analyze()` was executed on 3 000 random cases with NumPy 2.5.3, SciPy 1.18.1 and pandas 3.0.5 (mixtures of COSMIC v3.4 signatures, 167 cases with all 86 or a few less as references, or of artificial ones; random penalties, thresholds, label
  rules, mouse genome, excluded subgroups). Replaced: plots, process pool, progress bar, SigProfilerMatrixGenerator. The program stopped in 4 cases.
  - 9 158 decompositions (1 896 novel): same signatures and same decision in all of them. In 8 the shares differ by at most 0.02 percentage points: two trials of a round reach the same composition with equal errors, and
    the order of a Python `set` decides which one counts (seen by recording the trials of these cases).
  - 17 912 refitted samples: the refit to the de-novo signatures is equal in all of them. In the last refit one mutation is with another signature in 3 samples (equal errors as above), and 22
    samples differ because a novel signature was called SBS1 or SBS5, which does not happen with the names that SigProfilerExtractor gives.
  - The eight fit values of the samples with equal activities are equal except for 31 of 17 887 samples in which a norm is halfway between two values of 3 decimals.
- What the program does, not what its description says: the mouse penalty goes by position (1 and 16) in whatever list is fitted; for samples whose first pass leaves nothing to add, `add_remove_signatures` fails on an unset
  variable, `process_sample` ignores that, and the exposures are cut to whole numbers (326 samples have fewer mutations assigned than they contain).
- Totals that end in .5 (counts that are not whole numbers): of 150 further cases the program stops in 69 with `Mutation count not conserved`, because two sums of the same numbers are rounded to different
  sides; in the others 17 of 372 refitted samples differ from the library, all 342 decompositions are equal.
- **SigProfilerExtractor 1.6.1** `nndsvd.py`, `nmf_cpu.py` `_initialise_wh`, executed on 3 000 random matrices for the four `nmf_init` values. 2 057 matrices are floored at 1e-4 as in the program; of the 2 032 with full rank the start
  values are equal (8e-14 of the square root of the largest singular value) except for 3 matrices (`nndsvd`) and 4 (the others) with equal products of norms. Of the 943 matrices with zeros 124 differ for `nndsvd`, nearly all because a value
  that is 0 in exact arithmetic is ±1e-17 in LAPACK.
- Sign of the singular vectors: the signs of random pairs were changed inside `initialize()`. Component 2 and later stay the same (1 of 3 000 matrices differs, one with zeros). Component 1 stays the same for all 2 057 floored matrices
  and changes for 133 of the 943 matrices with zeros, because `np.all(u0 <= 0)` fails when a zero has come out as +1e-17; W then starts with a first column of noise.
- `sigProfilerExtractor(clustering_distance="correlation")` on 120 random cases (239 ranks): stabilities, signatures (2.2e-16), 3 837 exposures, standard errors, replicate fits, p-values and the selected rank equal.
- Boutsidis C., Gallopoulos E. (2008). SVD based initialization: A head start for nonnegative matrix factorization. Pattern Recognition 41(4):1350-1362. https://doi.org/10.1016/j.patcog.2007.09.010 (cited in `nndsvd.py`'s
  method; the text of the article was not consulted).

## Review 2026-12 (B23, WP33) - the chain with labels and the fits of the samples

- The 12 cases of the chain test have a new key `fits`: the statistics of every sample and their summary for every rank, as `sigProfilerExtractor()` 1.6.1 writes them to `*_Samples_stats.txt` and `All_solutions_stat.csv`. All other keys are the same after the new run.
- The labelled overloads (F176) have no counterpart in the originals, which take tables with row names: `spa_analyze` and `sigProfilerExtractor()` take the order of the rows of the input, and `whichSignatures` selects the columns by name. The expected values are those of the vector overloads and of the chain.

## Review 2026-12 (B23, WP34) - other classes than SBS-96, `cosmic_fit`, probabilities

- Opened and executed: SigProfilerAssignment 1.1.6 (`decomposition.py` `spa_analyze`, `decompose_subroutines.py` `signature_decomposition`, `probabilities`, `probabilities_per_mutation`), SigProfilerExtractor 1.6.1
  (`sigpro.py`, `subroutines.make_letter_ids`), label lists of sigProfilerPlotting 1.6.0.
- `spa_analyze()` on 700 random cases with artificial signatures, 70 for each of: SBS-96, DBS-78, ID-83, CN-48, SV-32, SBS-1536 with 96-channel references, SBS-1536 and SBS-288 with and without collapsing. Each case ran the
  chain after the extraction and `cosmic_fit`: names, signatures, shares, numbers of mutations and novel signatures equal; probabilities within 6e-15 (1 652 469 rows per channel, 7 264 per mutation); in 20 of 4 218 rows
  the printed L1 norm differs by 0.001: the exact value, computed with fractions, is a halfway case in all 20.
- The same comparison on 120 random mixtures of the COSMIC v3.6 signatures for DBS, ID and CN (GRCh37 files in the SigProfilerAssignment package; 0.0002 added to the first channel, so that every reference shares a channel with
  every signature): 247 decompositions and 741 refitted samples equal, probabilities within 6e-15 (51 483 rows). These cases are not stored.
- Background and connected signatures go by SBS names and the reference applies them to 96, 288 and 1 536 channels only; no rule exists for DBS, ID, CN and SV. With uncollapsed 288 or 1 536 channels the compositions of the
  decomposition do not use them.
- `cosmic_fit` stops (`SystemExit`) when samples and signatures both have another class than SBS-96 and `collapse_to_SBS96` is left at `True`, and with `KeyError` when subgroups are excluded for CN-48 or SV-32.
- Names: `sigProfilerExtractor()` executed with matrices of 5, 32, 48, 78, 83, 96, 100, 288, 384 and 1 536 channels gives `CH5A`, `SV32A`, `CNV48A`, `DBS78A`, `ID83A`, `SBS96A`, `CH100A`, `SBS288A`, `SBS384A`, `SBS1536A`.
  With 4 608 channels the program needs plotting packages that were not installed; `SBS4608A` is read in the source.
- `sigProfilerExtractor()` on 8 random matrices with 1 536 channels (12 ranks, factorisation replaced as in `sigprofiler_selectrank_oracle.py`): signatures (2.8e-17), exposures, stabilities, errors and the selected rank equal those of `SelectRank`.
