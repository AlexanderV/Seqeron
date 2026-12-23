# Ancestry Estimation (ADMIXTURE: Supervised / Projection and Unsupervised)

| Field | Value |
|-------|-------|
| Algorithm Group | Population Genetics |
| Test Unit ID | POP-ANCESTRY-001 |
| Related Projects | Seqeron.Genomics.Population |
| Implementation Status | Production |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Estimates the *ancestry (admixture) proportions* of individuals — what fraction of each genome derives from each of K reference populations — from biallelic SNP genotypes. Two forms of ADMIXTURE are implemented: **supervised / projection** (`EstimateAncestry`: reference-population allele frequencies are fixed and only each individual's ancestry vector q is estimated) and **unsupervised** (`EstimateAncestryUnsupervised`: allele frequencies F and proportions Q are estimated jointly) [1]. Both have block-bootstrap standard errors. Estimation maximizes the binomial admixture log-likelihood (Eq. 2 of [1]) with ADMIXTURE's block relaxation (default) or the FRAPPE EM update (Eq. 4 of [1]; optional). With F fixed the log-likelihood is concave in q, so the maximum is global; jointly in (Q, F) it is not, and the unsupervised result is a local maximum.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Admixed individuals carry chromosomal segments inherited from several ancestral populations. Given reference panels that summarize each ancestral population's allele frequencies, an individual's genome can be modeled as a mixture and the mixing weights (ancestry fractions) inferred. ADMIXTURE adopts the likelihood model of STRUCTURE but maximizes the likelihood instead of sampling the posterior [1]. When reference individuals of known ancestry are available, the problem becomes supervised: their allele frequencies are fixed and only the unknown individuals' Q is estimated [2][3, §2.10]; equivalently, "projection" mode loads fixed allele frequencies learned from a reference panel and projects new samples onto them [3, §2.14].

### 2.2 Core Model

Let g_ij ∈ {0,1,2} be the number of copies of allele 1 at SNP j of individual i; q_ik the fraction of individual i's genome from population k; f_kj the allele-1 frequency in population k at SNP j [1]. Under random union of gametes the genotype is binomial with success probability Σ_k q_ik f_kj, giving the log-likelihood (Eq. 2 of [1]):

```
L(Q,F) = Σ_i Σ_j { g_ij · ln( Σ_k q_ik f_kj ) + (2 − g_ij) · ln( Σ_k q_ik (1 − f_kj) ) }
```

With F held fixed, the FRAPPE EM update for the ancestry vector is (Eq. 4 of [1]):

```
q_ik^{n+1} = (1 / 2J) · Σ_j [ g_ij · a^n_ijk + (2 − g_ij) · b^n_ijk ]
a^n_ijk = q^n_ik f_kj / ( Σ_m q^n_im f_mj )
b^n_ijk = q^n_ik (1 − f_kj) / ( Σ_m q^n_im (1 − f_mj) )
```

where J is the number of (informative) SNPs. The EM is the method of FRAPPE (Tang et al. 2005 [4]). ADMIXTURE's default, block relaxation [1], instead maximizes at each step the second-order Taylor expansion of L over {q ≥ 0, Σq = 1} (sequential quadratic programming). Convergence is declared once the log-likelihood gain falls below ε (Eq. 5 of [1]; ADMIXTURE default ε = 10⁻⁴).

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Hardy-Weinberg proportions within each ancestral source (random union of gametes) | The binomial form of Eq. 2 no longer holds; estimates biased |
| ASM-02 | Supervised only: reference allele frequencies f_kj are correct and fixed | Wrong panels propagate directly into wrong q |
| ASM-03 | SNPs approximately independent (no strong LD) | EM treats markers as independent factors; LD inflates effective information |
| ASM-04 | Reference panels share the same SNP set/order as the genotype vector (index alignment) | Mismatched indexing scrambles f_kj |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Σ_k q_ik = 1 for every individual | Eq. 4 divides by 2J and Σ_k(g·a + (2−g)·b) = g + (2−g) = 2 per SNP; constraint Σ_k q_ik = 1 [1] |
| INV-02 | 0 ≤ q_ik ≤ 1 | q_ik ≥ 0 in Eq. 4 and they sum to 1 (constraint q_ik ≥ 0 [1]) |
| INV-03 | L(Q^{n+1}) ≥ L(Q^n) | EM is a monotone ascent algorithm; basis of the Eq. 5 stopping rule [1] |
| INV-04 | Identical reference panels keep a uniform q uniform | Eq. 4 numerators/denominators are proportional ⇒ uniform is a fixed point |

### 2.5 Supervised and Unsupervised Estimation

| Aspect | `EstimateAncestry` (supervised / projection) | `EstimateAncestryUnsupervised` |
|--------|-----------------------------------------------|--------------------------------|
| Allele frequencies F | fixed, given by reference panels | estimated jointly with Q |
| Optimizer | block relaxation on q (default) or FRAPPE EM (Eq. 4) [1] | block relaxation on q and f with quasi-Newton acceleration (default), or FRAPPE EM (Eqs. 3-4) [1][5] |
| Maximum | global (concave) | local; depends on the seed |
| Labels | reference ids | K1..Kk, up to K! permutations [1] |

### 2.6 Unsupervised estimation and standard errors

Unsupervised: random start, five EM steps, then each iteration updates every individual's q (F fixed) and every SNP's f (Q fixed) by one sequential-quadratic-programming step; the quasi-Newton extrapolation of Zhou, Alexander & Lange [5] with q = 3 secant conditions (x1 = M(x), x2 = M(x1), u = x1 - x, v = x2 - x1, x_qn = x1 - V (U'U - U'V)^-1 U'(x - x1)), projected onto the feasible set, is kept only if its log-likelihood exceeds that of x2. Iteration stops when |ΔL| < ε. q and f stay in [1e-5, 1 - 1e-5] (ADMIXTURE 1.3.0 output; same bounds in OpenADMIXTURE.jl).

Standard errors (ADMIXTURE `-B` [1][3]): moving-block bootstrap with blocks of h consecutive SNPs, h = ceil(10 Mb / mean within-chromosome marker spacing) (or given), ceil(J/h) blocks per replicate truncated to J SNPs; each replicate is re-estimated from the point estimate with 3 iterations; SE = sample standard deviation (B - 1), bias = mean - estimate.

### 2.7 Supervised estimation (`--supervised`)

Reference individuals have 100 % ancestry from one population: their rows of Q are constants and F is estimated from **all** individuals together with the Q of the unlabelled ones [2][3, §2.10]. `populationLabels` follows the `.pop` file: a label beginning with a letter or digit is a reference; null, blank, `-` or any other first character is unknown; K = number of distinct labels, ordered by first appearance (ADMIXTURE 1.3.0 `.Q` columns). As in ADMIXTURE's output a reference q is 1 − (K−1)·1e-5 / 1e-5. This differs from projection (`EstimateAncestry`), where F is given.

### 2.8 Cross-validation (`--cv`)

The non-missing genotypes are partitioned at random into v (default 5) roughly equally sized folds [2][3, §2.1]. For each fold its genotypes are masked as missing, Q and F are re-estimated from the full-data estimate with `iterations` (ADMIXTURE `-c`, default 3) iterations, each masked genotype is predicted by μ̂ = 2 Σ_k q̃_ik f̃_kj, and the reported error is the mean over all masked entries of the deviance residual d(n, μ̂) = n ln(n/μ̂) + (2−n) ln((2−n)/(2−μ̂)) (Eq. 3 of [2]). ADMIXTURE 1.3.0 assigns each genotype an independent random fold; here fold sizes differ by at most one. Its random stream is not reproduced, so errors agree statistically.

### 2.9 Penalized estimation (`-l`, `-e`)

Maximize L(Q,F) − λ Σ_ik ln(1 + q_ik/ε) / ln(1 + 1/ε) [2][3, §2.12], an approximate ℓ0 penalty that drives small coefficients to zero; ε ∈ (0,1) (default 0.1, the value ADMIXTURE 1.3.0 applies when `-e` is omitted). Each q update replaces the concave penalty by its tangent at the current q (reweighted ℓ1, the reference the paper cites for the penalty), solves the same quadratic programme and accepts only an increase of the penalized objective. The objective is not concave: the result is a local maximum. Block relaxation only (ADMIXTURE 1.3.0: "Penalized EM algorithm not implemented").

### 2.10 Haploid genotypes (`--haploid`)

`AncestryHaploidy(Specification, Sexes, SnpChromosomes)` takes the `--haploid` argument [3, §2.13]: `*`, or `sex:chromosomes` with sex `male`, `female` or `*` and chromosomes `*` or a comma-separated list (`male:23,24`). It is accepted by `EstimateAncestry`, `EstimateAncestryBootstrap` (parameter `haploidy`) and by the unsupervised, supervised and cross-validation entry points (`UnsupervisedAncestryOptions.Haploidy`). A hemizygous genotype is coded as homozygous (0 or 2); a heterozygote in a haploid cell is an error. A haploid genotype is one allele, so it carries weight w = 1/2 in Eq. 2 (ln p or ln(1−p)) and hence in the EM sums (denominator = number of alleles), the gradients and Hessians of both blocks and the bootstrap replicates; the penalty is not weighted. The manual gives only the syntax and coding; the weight was established against the ADMIXTURE 1.3.0 binary (log-likelihood equal to 6 decimals in projection; Evidence).

Two differences from the binary, both on the side of the manual and of the model:

- A sex of `*` covers every individual. The 1.3.0 binary leaves individuals of unknown sex (.fam code 0) diploid even for `--haploid="*"`, although the manual calls this "All data is haploid".
- In cross-validation the residual of a haploid genotype is the binomial deviance of one allele, w·d(n, μ̂). The binary reports `CV error = 0.00000` when all data are haploid, so it cannot choose K there.

The binary accepts some malformed specifications silently (`male:1;female:2`); here they are rejected. Chromosome names are compared as text (ADMIXTURE requires numbers). Only one `sex:chromosomes` rule can be given, as in ADMIXTURE.

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| individuals | IEnumerable<(string IndividualId, IReadOnlyList<int> Genotypes)> | required | Individuals; `Genotypes[j]` = allele-1 count at SNP j | each value in {0,1,2}; length = panel SNP count |
| referencePops | IEnumerable<(string PopulationId, IReadOnlyList<double> AlleleFrequencies)> | required | Fixed reference allele-1 frequencies, one per SNP | each in [0,1]; same SNP order across panels |
| maxIterations | int | 100 | Iteration budget per individual | ≥ 0 |
| algorithm | AncestryAlgorithm | BlockRelaxation | `BlockRelaxation` or `FrappeEm` | defined enum value |
| tolerance | double | 1e-4 | Stop when the log-likelihood gain is below this (Eq. 5; ADMIXTURE `-C`) | ≥ 0 |

`EstimateAncestryUnsupervised(individuals, populations, UnsupervisedAncestryOptions?)`: K ≥ 1; options `Seed` (43), `Algorithm`, `SecantConditions` (3; 0 = none), `Tolerance` (1e-4), `MaxIterations` (1000), `Bootstrap` (null), `Lambda` (0), `Epsilon` (0.1). `EstimateAncestrySupervised(individuals, populationLabels, options?)` (§2.7). `CrossValidateAncestry(individuals, populations, folds = 5, options?, iterations = 3, populationLabels?)` (§2.8). `EstimateAncestry` and `EstimateAncestryBootstrap` take `lambda` (0) and `epsilon` (0.1) (§2.9). `EstimateAncestryBootstrap(individuals, referencePops, AncestryBootstrapOptions?, maxIterations, tolerance)`: supervised estimates with standard errors. `AncestryBootstrapOptions`: `Replicates` (200, ≥ 2), `BlockSize` or `SnpPositions` (one required; h < J), `Iterations` (3), `Seed` (43).

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| AncestryProportion.IndividualId | string | Echoes the input id |
| AncestryProportion.Proportions | IReadOnlyDictionary<string,double> | Ancestry fraction keyed by reference-population id; sums to 1 (INV-01) |

### 3.3 Preconditions and Validation

Unsupervised and bootstrap entry points require equal genotype lengths and at least one genotype per individual (`ArgumentException`, no skipping); a SNP without any genotype has F = NaN. `AncestryModelResult` carries `Individuals`, `Populations` (frequencies of the counted allele; ADMIXTURE's `.P` refers to the other `.bed` allele), `LogLikelihood`, `Iterations`, `Converged`, `Bootstrap`.

Genotypes are indexed parallel to the reference allele-frequency vectors. Empty `individuals` or empty `referencePops` → empty result. A genotype value outside {0,1,2} is missing: that SNP contributes no likelihood term and is excluded from J. A SNP whose observed allele has frequency 0 in every panel (likelihood 0 for every q) is excluded the same way. `ArgumentException`: an individual whose genotype length ≠ the panel SNP count (the message names the individual, as in the bootstrap entry point), panels of different length, frequency outside [0,1] or NaN, duplicate population id, null list, or an individual with no informative genotype (ADMIXTURE stops on an all-missing individual). `ArgumentNullException` / `ArgumentOutOfRangeException` for null arguments and invalid `maxIterations`, `tolerance`, `algorithm`.

## 4. Algorithm

### 4.1 High-Level Steps

1. Validate options and panels; if there are no individuals or no panels, return nothing. K = number of panels.
2. For each individual of matching length: select the informative SNPs; start at q = 1/K (the objective is concave, so the start does not affect the maximum).
3. Repeat up to `maxIterations`:
   - block relaxation: compute gradient and Hessian of Eq. 2, solve the quadratic programme on the simplex by a primal active-set method, and backtrack along the step until L does not decrease;
   - EM: apply Eq. 4.
4. Stop when the gain of L is below `tolerance` (Eq. 5).
5. Emit q keyed by reference-population id.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

- ε = 10⁻⁴ log-likelihood convergence tolerance (`AncestryLogLikelihoodTolerance`), from Eq. 5 of [1].
- A genotype is informative iff it lies in {0,1,2}; J is the count of informative SNPs for the individual.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| Block relaxation, one individual | O(iterations · (J·K² + K³)) per active-set change | O(J + K²) | quadratically convergent |
| EM, one individual | O(iterations · J · K) | O(J + K) | linearly convergent |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [PopulationGeneticsAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs)

- `PopulationGeneticsAnalyzer.EstimateAncestry(individuals, referencePops, maxIterations)`: public entry; iterates individuals and emits `AncestryProportion`.
- `AncestrySqpStep` / `MaximizeQuadraticOnSimplex` (private): block-relaxation update; linear systems via `StatisticsHelper.SolveLinearSystem`.
- `AncestryEmStep` (private): FRAPPE EM (Eq. 4).
- `EstimateAncestryUnsupervised`, `EstimateAncestryBootstrap` and the joint model: [PopulationGeneticsAnalyzer.Ancestry.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.Ancestry.cs).
- `AncestryLogLikelihood(...)` (private): Eq. 2 log-likelihood used for the line search and the Eq. 5 stopping rule.

### 5.2 Current Behavior

`EstimateAncestry` never updates F and returns exact zeros, whereas ADMIXTURE clamps q to [1e-5, 1−1e-5]; the unsupervised path applies that clamp. Cross-check (2026-12-23): ADMIXTURE 1.3.0 `-P` agrees within 2e-5 on 5 simulated sets (K=2..8, 100..20000 SNPs); scipy SLSQP on 1864 individuals, including 0/1 frequencies and missing calls. ADMIXTURE counts the other `.bed` allele, so it is run on 2−g (or 1−f). Unsupervised against ADMIXTURE 1.3.0: see the Evidence file (Q within 4e-5 where both reach the same maximum). No search/matching over a text is performed, so the repository suffix tree is **not applicable** to this unit (the work is per-locus arithmetic, not substring occurrence finding).

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Binomial admixture log-likelihood, Eq. 2 of [1].
- Block relaxation (SQP on the Q block) [1]; FRAPPE EM ancestry update, Eq. 4 of [1] / [4].
- Σ_k q_ik = 1, q_ik ≥ 0, 0 ≤ f_kj ≤ 1 constraints [1].
- Eq. 5 convergence rule with ADMIXTURE default ε = 10⁻⁴ [1].
- Supervised/projection semantics: F fixed, only Q estimated [2][3].

**Differences from the ADMIXTURE program:** supervised estimation has no quasi-Newton acceleration (with F fixed each individual is one concave problem) and no clamping of q or f. The random start and bootstrap generator are not ADMIXTURE's, so a given seed does not reproduce its draws.

**Also implemented:** `--supervised` (§2.7), `--cv` (§2.8), `-l`/`-e` (§2.9).

**Haploid data (`--haploid`):** see §2.10.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Iteration budget via `maxIterations` plus Eq. 5 stop | Assumption | With EM the budget/criterion can stop short of the maximum (observed |Δq| up to 0.13 at defaults); block relaxation does not | accepted | Evidence Assumption 1 |
| 2 | Out-of-range genotype treated as missing | Assumption | Determines which SNPs contribute | accepted | Evidence Assumption 2 |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Empty individuals or empty reference panels | Empty result | Nothing to estimate |
| Genotype length ≠ panel SNP count | `ArgumentException` naming the individual | Index alignment cannot be guaranteed (ASM-04); ADMIXTURE input is one genotype matrix, so every individual covers every SNP |
| Genotype value outside {0,1,2} | SNP skipped (missing) | No binomial term in Eq. 2 |
| No informative SNP for an individual | `ArgumentException` | q undefined; ADMIXTURE rejects it |
| Allele absent from every panel at a SNP | SNP skipped | Term is −∞ for every q |
| Identical reference panels | q stays uniform | INV-04 |

### 6.2 Limitations

Treats SNPs as independent (ASM-03), so strong LD overstates information. Quality depends entirely on the supplied reference panels (ASM-02). With linearly dependent panels the maximum is not unique (identical panels keep the uniform start). Unsupervised estimation can stop in different local maxima for different seeds (small samples in particular); compare several seeds by log-likelihood. Three bootstrap iterations (ADMIXTURE's default) understate the fully re-optimized standard error by about 4% on the tested data.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
var individuals = new[] { ("ind1", (IReadOnlyList<int>)new[] { 2, 0 }) };
var refs = new[]
{
    ("A", (IReadOnlyList<double>)new[] { 0.8, 0.2 }),
    ("B", (IReadOnlyList<double>)new[] { 0.2, 0.8 }),
};
var result = PopulationGeneticsAnalyzer.EstimateAncestry(
    individuals, refs, maxIterations: 1, PopulationGeneticsAnalyzer.AncestryAlgorithm.FrappeEm).Single();
// result.Proportions["A"] == 0.8, result.Proportions["B"] == 0.2  (one EM iteration, Eq. 4)
// the default block relaxation returns the maximum-likelihood estimate (1, 0)
```

**Numerical walk-through:** start q = (0.5,0.5), f_A=(0.8,0.2), f_B=(0.2,0.8), g=(2,0).
SNP1 (g=2): mix1 = 0.5·0.8+0.5·0.2 = 0.5; contribution to A = 2·(0.5·0.8/0.5) = 1.6, to B = 2·(0.5·0.2/0.5) = 0.4.
SNP2 (g=0): mix2 = 0.5·0.8+0.5·0.2 = 0.5; contribution to A = 2·(0.5·0.8/0.5) = 1.6, to B = 0.4.
q_A = (1.6+1.6)/(2·2) = 0.8, q_B = (0.4+0.4)/4 = 0.2.

### 7.3 Related Tests, Evidence, or Documents

- Tests: [PopulationGeneticsAnalyzer_EstimateAncestry_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Population/PopulationGeneticsAnalyzer_EstimateAncestry_Tests.cs) — covers `INV-01`–`INV-04`; [PopulationGeneticsAnalyzer_UnsupervisedAncestry_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Population/PopulationGeneticsAnalyzer_UnsupervisedAncestry_Tests.cs) — unsupervised and bootstrap
- Evidence: [POP-ANCESTRY-001-Evidence.md](../../../docs/Evidence/POP-ANCESTRY-001-Evidence.md)
- Related algorithms: [F_Statistics](../Population_Genetics/F_Statistics.md)

## 8. References

1. Alexander DH, Novembre J, Lange K. 2009. Fast model-based estimation of ancestry in unrelated individuals. Genome Research 19(9):1655–1664. https://doi.org/10.1101/gr.094052.109
2. Alexander DH, Lange K. 2011. Enhancements to the ADMIXTURE algorithm for individual ancestry estimation. BMC Bioinformatics 12:246. https://doi.org/10.1186/1471-2105-12-246
3. Alexander DH, Shringarpure SS, Novembre J, Lange K. ADMIXTURE 1.4 Software Manual (§2.10 Supervised analysis, §2.14 Projection analysis). https://dalexander.github.io/admixture/admixture-manual.pdf
4. Tang H, Peng J, Wang P, Risch NJ. 2005. Estimation of individual admixture: analytical and study design considerations. Genetic Epidemiology 28(4):289–301. https://doi.org/10.1002/gepi.20064 (FRAPPE; cited via [1], not opened)
5. Zhou H, Alexander D, Lange K. 2011. A quasi-Newton acceleration for high-dimensional optimization algorithms. Statistics and Computing 21:261–273. https://doi.org/10.1007/s11222-009-9166-3
