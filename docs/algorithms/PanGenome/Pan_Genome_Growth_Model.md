# Pan-Genome Growth Model (Heaps' Law)

| Field | Value |
|-------|-------|
| Algorithm Group | PanGenome |
| Test Unit ID | PANGEN-HEAP-001 |
| Related Projects | Seqeron.Genomics.Metagenomics |
| Implementation Status | Production |
| Last Reviewed | 2026-12-25 |

## 1. Overview

The pan-genome growth model quantifies how many *new* gene clusters are discovered as additional genomes of a species are sequenced, and from that decides whether the pan-genome is **open** (new genes keep accumulating) or **closed** (the gene pool is bounded). It fits Heaps' law `n(N) = K · N^(−α)` to the number of new gene clusters contributed by the N-th genome, averaged over all genome orderings, following the micropan `heaps()` reference implementation [3] of the model introduced by Tettelin et al. [1][2]. The fit is a deterministic least-squares estimate over box-constrained parameters; the open/closed verdict is the threshold rule α < 1 ⇒ open [2][3].

## 2. Scientific / Formal Basis

### 2.1 Domain Context

A species pan-genome is the union of all gene families (clusters / ortholog groups) found across its sequenced strains, partitioned into a **core genome** (present in essentially all strains) and a **dispensable genome** (subset-shared and strain-specific genes) [2]. In *S. agalactiae* the core is ≈80% of any single genome, and sequencing successive strains keeps revealing strain-specific genes (161 new at the 2nd genome, 54 at the 5th, with an asymptote of ≈33 new genes per additional genome) — evidence of an open pan-genome [1].

### 2.2 Core Model

For a binary gene presence/absence matrix (genomes × clusters), order the genomes and record, for the N-th genome (N = 2, 3, …, G), the number of clusters that appear for the first time at position N. Heaps' law models this new-gene curve as a power law [2][3]:

```
n(N) = K · N^(−α)
```

where `K` is the intercept and `α` the decay exponent [3]. Parameters are estimated by minimizing the micropan objective over pooled (N, count) points from many random orderings [3]:

```
J(K, α) = sqrt( Σ_i (y_i − K · x_i^(−α))² ) / |x|
```

with box constraints `K ∈ [0, 10000]`, `α ∈ [0, 2]` and start values `(mean count at N=2, 1)` [3].

Only the mean count at each N affects the minimizer, and its expectation over all G! orderings has
a closed form: a cluster present in k of G genomes first appears at position N with probability
`C(G−N, k−1)/C(G, k)` (hypergeometric rarefaction, as vegan `specaccum(method="exact")` [4];
Tettelin 2005 averaged over all orderings [1]). This is the n.perm → ∞ limit of micropan's random
sampling and is the default.

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Open ⇔ α < 1; closed ⇔ α > 1 | micropan rule "If alpha>1.0 ... closed, if alpha<1.0 ... open" [3]; Tettelin 2008 [2] |
| INV-02 | New-gene count at position N (N≥2) = clusters present at N but absent in all earlier positions (first appearance) | micropan `(cm==1)[i] & (cm==0)[i−1]` over the cumulative-sum matrix [3] |
| INV-03 | Presence is binary: a cluster counts once per genome regardless of copy number | micropan binarization `pan.matrix[pan.matrix>0] <- 1` [3] |
| INV-04 | Fitted α ∈ [0, 2] and K ∈ [0, 10000] | optim box bounds [3] |
| INV-05 | For points exactly on a single power curve within bounds, the recovered (K, α) equal the analytic solution | unique global minimum of J at J=0 [3] |
| INV-06 | predictor(N) = K · N^(−α) is non-increasing in N for α ≥ 0 | monotonicity of `N^(−α)` [3] |

### 2.5 Comparison with Related Methods

| Aspect | Heaps' law (this model) | Tettelin 2005 exponential decay |
|--------|-------------------------|---------------------------------|
| New-gene form | `K · N^(−α)` (power law) [2][3] | `κ·exp(−n/τ) + tg(θ)` (exp. + asymptote) [1] |
| Openness criterion | α < 1 ⇒ open [2][3] | asymptote tg(θ) > 0 ⇒ open [1] |
| Fit method | least squares over (K, α), box-bounded [3] | nonlinear least squares (3 params) [1] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `matrix` | `IEnumerable<GenePresenceRow>` | required | Gene presence/absence rows, one per genome | nullable; rows with no clusters → degenerate fit |
| `permutations` | `int` | 0 | 0 = all orderings (closed form); > 0 = sampled orderings (micropan n.perm), 1 = given row order | ≤ 0 means all |
| `genomes` (overload) | `IReadOnlyDictionary<string, IReadOnlyList<(string GeneId, string Sequence)>>` | required | Genomes to cluster then fit | nullable/empty → degenerate fit |
| `identityThreshold` (overload) | `double` | 0.9 | CD-HIT identity cutoff for clustering | [0,1] |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `Intercept` | `double` | Heaps' law K (micropan "Intercept"), in [0, 10000] |
| `Alpha` | `double` | Heaps' law decay exponent α (micropan "alpha"), in [0, 2] |
| `IsOpen` | `bool` | `true` ⇔ α < 1 (open pan-genome) |
| `PredictNewGenes` | `Func<int,double>` | `N ↦ Intercept · N^(−Alpha)` (expected new genes at the N-th genome) |

### 3.3 Preconditions and Validation

Null or empty input, or fewer than 2 genomes, yields a degenerate fit `(Intercept=0, Alpha=0, IsOpen=false, predictor→0)` rather than an exception, because the new-gene curve `N = 2..G` is undefined below 2 genomes [3]. When α is not identifiable (G = 2: one abscissa; or no new cluster at any N) α = 1, micropan's start value, is reported (`IsOpen = false`); K = 2·mean(y) (0 for an all-zero curve). Cluster presence is read from `GenePresenceRow.GenePresence` (true = present); duplicate/over-counted presence is collapsed to binary [3]. Cluster ordering across rows is stabilized by first appearance so the matrix columns are deterministic.

## 4. Algorithm

### 4.1 High-Level Steps

1. Collect the distinct cluster IDs (matrix columns) and build a binary presence vector per genome (any present → 1) [3].
2. Default: from the histogram of cluster occupancies compute the expected number of first appearances at each N = 2..G over all orderings [4].
3. `permutations > 0`: instead count first appearances along sampled orderings (1 = given row order; otherwise Fisher-Yates shuffles of the rows sorted by genome id, as micropan `panMatrix()` orders them) and pool `x = rep(2:G, permutations)`, `y` = stacked counts [3].
4. Minimize `J(K,α) = sqrt(Σ(y − K·x^(−α))²)/|x|` over `K ∈ [0,10000]`, `α ∈ [0,2]` from start `(mean y at N=2, 1)` [3].
5. Return K, α, `IsOpen = α < 1`, and the predictor `N ↦ K·N^(−α)` [3].

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

- New-gene rule (INV-02): cluster c is new at position N iff `cumsum_c[N] == 1 && cumsum_c[N−1] == 0` [3].
- Open/closed rule (INV-01): α < 1 ⇒ open, α > 1 ⇒ closed; the boundary α = 1 is treated as not-open (strict inequality) [3].
- Box constraints: K ∈ [0, 10000], α ∈ [0, 2]; start `(mean count at N=2, 1)` [3].

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| New-gene curve, all orderings | O(G · C + G²) | O(G · C) | G genomes, C clusters |
| New-gene curve, sampled | O(P · G · C) | O(G · C) | P permutations |
| Objective evaluation | O(P · G) | O(P · G) | per (K,α) point pool size |
| Bounded minimization | O(I · P · G) | O(P · G) | I = objective evaluations of L-BFGS-B (5 per search point with the difference gradient) |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [PanGenomeAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/PanGenomeAnalyzer.cs)

- `PanGenomeAnalyzer.FitHeapsLaw(IEnumerable<GenePresenceRow>, int)`: canonical Heaps' fit over a presence/absence matrix.
- `PanGenomeAnalyzer.FitHeapsLaw(IReadOnlyDictionary<...>, double, int)`: convenience overload — clusters genomes, builds the matrix, then delegates to the canonical fit.
- `PanGenomeAnalyzer.CreatePresenceAbsenceMatrix(genomes, clusters)`: builds the binary matrix the fit consumes.

### 5.2 Current Behavior

The new-gene curve is computed exactly per INV-02 over the binary matrix. The micropan `optim(L-BFGS-B)` call is run with `StatisticsHelper.MinimizeLbfgsb` (port of the L-BFGS-B 2.3 search R uses, per-parameter bounds, `optim`'s finite-difference gradient with `ndeps` 1e-3 and default control `factr` 1e7, `pgtol` 0, `maxit` 100), so the reported (K, α) is where that search stops, not necessarily the exact minimum of J: for y = [8, 4] it is α = 1.709464, K = 26.16296 against the exact 1.709511, 26.16400. The default fit is exact and independent of row order; sampled orderings use a fixed seed (sampled fits of small matrices scatter widely across α = 1, which is why sampling is not the default). **Search reuse:** the suffix tree is **not** applicable — this unit does no substring/pattern search; it counts set first-appearances and fits a power curve, so no occurrence-enumeration structure is involved.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Model `n(N) = K · N^(−α)` and objective `J = sqrt(Σ(y−K·x^(−α))²)/|x|` [3].
- First-appearance new-gene counting `(cm==1)[i] & (cm==0)[i−1]`, index starting at N=2 [3].
- Binarization of presence (>0 → 1) [3].
- Box bounds K∈[0,10000], α∈[0,2]; start `(mean y at N=2, 1)` [3].
- Open/closed rule α < 1 ⇒ open [2][3].

**Intentionally simplified:**

- Nothing in the fit itself. Rounding differences of 1 ulp can move the end point of the search (the last line searches run at the noise floor of the finite-difference gradient), in R as here; see §6.2.

**Not implemented:**

- (The Tettelin 2005 exponential decay, micropan `chao()` and `binomixEstimate()` are separate methods, §9.)
- Confidence intervals / percentile bands over permutations; **users should rely on:** repeated calls with larger `permutations` if dispersion is needed.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Coordinate descent instead of L-BFGS-B | Deviation | results differed from micropan | fixed 2026-12 | `optim(method="L-BFGS-B")` ported; compared with R 4.3.3 |
| 2 | All-orderings mean instead of 100 random orderings | Choice | Expected value of micropan's sample; no Monte-Carlo noise | accepted | Sampling available with `permutations > 0` (RNG stream differs from R `sample()`) |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| 0 or 1 genome | Degenerate fit (0,0,false), predictor→0 | curve N=2..G empty [3] |
| null / empty matrix | Degenerate fit, no exception | nothing to fit |
| Duplicate presence of a cluster | Counts once (binary) | binarization [3] |
| Constant new-gene curve | α = 0, K = mean count, open | best power fit of a constant [3] |
| Curve on exact power law | (K, α) close to the exact values (about 1e-4 relative) | micropan's optimiser stops on `factr` |

### 6.2 Limitations

The fit is meaningful only with several genomes (Tettelin 2008 emphasizes many strains [2]); with few genomes α is poorly determined. The α∈[0,2] bound caps very steep decays at 2 (matching micropan). The optimiser is unscaled and uses a fixed difference step, so on ill-conditioned curves (very few genomes, large K) its end point depends on rounding: in a comparison of 1,745 curves with R 4.3.3, 1,704 agreed within 1e-8; the others (up to 3e-3 in α) are cases where R's own result moves by as much when the objective is changed by 1 ulp. Sampled fits (`permutations > 0`) are Monte-Carlo estimates and can cross α = 1 for small G.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
var genomes = /* IReadOnlyDictionary<string, IReadOnlyList<(string GeneId, string Sequence)>> */;
var clusters = PanGenomeAnalyzer.ClusterGenes(genomes).ToList();
var matrix = PanGenomeAnalyzer.CreatePresenceAbsenceMatrix(genomes, clusters);
var fit = PanGenomeAnalyzer.FitHeapsLaw(matrix); // all genome orderings
// fit.IsOpen == fit.Alpha < 1.0; fit.PredictNewGenes(50) = expected new genes at genome 50
```

**Numerical walk-through:** With `permutations: 1` (given order), a matrix where genome 2 introduces 8 clusters absent in genome 1 and genome 3 introduces 4 clusters absent in genomes 1–2 gives the new-gene curve `x=[2,3], y=[8,4]`. Solving `K·2^(−α)=8`, `K·3^(−α)=4`: `8/4=(3/2)^α ⇒ α = ln2/ln(3/2) = 1.7095113`, `K = 8·2^α = 26.1640014`; micropan's search (and this method) stops at α = 1.709464, K = 26.162963. Since α > 1, the pan-genome is **closed**.

### 7.3 Related Tests, Evidence, or Documents

- Tests: [PanGenomeAnalyzer_FitHeapsLaw_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Metagenomics/PanGenomeAnalyzer_FitHeapsLaw_Tests.cs) — covers `INV-01`–`INV-06`
- Evidence: [PANGEN-HEAP-001-Evidence.md](../../../docs/Evidence/PANGEN-HEAP-001-Evidence.md)

## 8. References

1. Tettelin H, Masignani V, Cieslewicz MJ, Donati C, Medini D, et al. 2005. Genome analysis of multiple pathogenic isolates of *Streptococcus agalactiae*: Implications for the microbial "pan-genome". PNAS 102(39):13950–13955. https://doi.org/10.1073/pnas.0506758102
2. Tettelin H, Riley D, Cattuto C, Medini D. 2008. Comparative genomics: the bacterial pan-genome. Current Opinion in Microbiology 11(5):472–477. https://doi.org/10.1016/j.mib.2008.09.006
3. Snipen L, Liland KH. micropan: Microbial Pan-Genome Analysis — `heaps()` (R/powerlaw.R). https://raw.githubusercontent.com/larssnip/micropan/master/R/powerlaw.R
4. vegan `specaccum()` (R/specaccum.R), method "exact". https://raw.githubusercontent.com/vegandevs/vegan/master/R/specaccum.R

## 9. Companion size estimators

Additive methods in `PanGenomeAnalyzer.SizeEstimators.cs`, all on the same presence/absence matrix
(a genome-dictionary overload clusters first).

### 9.1 Tettelin 2005 exponential decay (`FitExponentialDecay`)

- Model [1]: core `F_c(n) = κ_c·exp(−n/τ_c) + Ω`; strain-specific `F_s(n) = κ_s·exp(−n/τ_s) + tg(θ)`.
- Sampling [1]: strains added "in all possible combinations"; `N = 8!/[(n−1)!·(8−n)!] = n·C(8,n)`
  measurements at n (the n-th genome times the set of n−1 before it). Core = clusters present in all
  n; new = clusters of the n-th genome absent from the other n−1. The means are computed in closed
  form: `core(n) = Σ_k h_k·C(k,n)/C(G,n)`, `new(n)` = the all-orderings curve of §2.2.
- Fit: unweighted least squares on the means, core over n = 1..G, new genes over n = 2..G. The
  paper's main text says only "least-squares fit" (its Supporting Text could not be obtained), so
  objective and ranges were identified from the paper's Figs. 2-3: scipy `curve_fit` on the squares
  (per-n averages) read from the figures gives κ_c = 611, τ_c = 2.09, Ω = 1812 (paper 610 ± 38,
  2.16 ± 0.28, 1806 ± 16) and κ_s = 476, τ_s = 1.51, tg(θ) = 32.9 (paper 476 ± 62, 1.51 ± 0.15,
  33 ± 3.5); weighting by the number of measurements (κ_c = 510) or a core fit over n = 2..G
  (κ_c = 451) does not.
- Optimiser: for fixed τ the model is linear in (κ, A), so τ alone is searched (log grid + Brent,
  τ ∈ [0.05, 1e4]); no start values. Standard errors are the asymptotic `s²(JᵀJ)⁻¹` ones (scipy
  `curve_fit`), r² is on the means. No interior minimum, or fewer than 3 points → `Converged = false`
  (NaN); a constant curve → κ = 0, A = constant, τ undefined.
- Scope: genes are the CD-HIT clusters (or the caller's matrix), not the paper's three FASTA3
  searches; the pan-genome size curve of the paper's Supporting Text is not provided.

### 9.2 Chao estimate (`EstimatePanGenomeSizeChao`)

micropan `chao()` [3]: `round(S + y₁²/(2·y₂))`, S observed clusters, y_k clusters in exactly k
genomes; the unrounded value is `MetagenomicsAnalyzer`'s Chao1 (called, not duplicated). y₂ = 0
throws, as micropan stops.

### 9.3 Binomial mixture (`EstimateBinomialMixture`)

micropan `binomixEstimate()` [3] (Hogg et al. 2007; Snipen et al. 2009): K binomial components, one
fixed at the core detection probability (default 1); zero-truncated likelihood over
`θ_g = C(G,g)·Σ_j π_j p_j^g (1−p_j)^(G−g)`; R `constrOptim` (log-barrier Nelder-Mead,
`StatisticsHelper.MinimizeConstrainedNelderMeadR`), micropan's start values, maxit 300, reltol 1e-6.
`PanSize = n + round(n·θ₀/(1−θ₀))`, `CoreSize = round(PanSize·Σ_{p_j ≥ core} π_j)`,
`BIC = −2·log L + ln(n)·(2K−1)` (micropan's penalty; one more than the 2K−2 free parameters, which
does not change the choice of K). `Best` is the smallest BIC (micropan's "increase K.range" warning
reads the Pan.size column instead of BIC; that is not reproduced). Checked against micropan 2.1 in
R 4.3.3: 440 values (40 random matrices, 3-50 genomes, 20-3000 clusters; K = 2..6, core
probability 1 and 0.95; Chao) — identical, the mixture parameters and BIC bit for bit.
