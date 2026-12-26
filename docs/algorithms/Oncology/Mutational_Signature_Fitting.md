# Mutational Signature Fitting (NNLS Refitting and Cosine Similarity)

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology / Mutational Signatures |
| Test Unit ID | ONCO-SIG-002 |
| Related Projects | Seqeron.Genomics.Oncology |
| Implementation Status | Framework |
| Last Reviewed | 2026-12-26 |

## 1. Overview

Given an observed mutational catalog (e.g. a 96-channel SBS spectrum from ONCO-SIG-001) and a set of
caller-supplied reference signatures, *signature refitting* estimates how much each reference signature
contributes to the catalog. The contribution (exposure) vector is the non-negative least-squares (NNLS)
solution that best reconstructs the catalog as a non-negative linear combination of the signatures [1][3].
The module also computes the cosine similarity between two vectors — used both to compare catalogs/signatures
and to score how faithfully the fit reconstructs the observed catalog [1][4]. The fit is exact (a
deterministic convex optimisation), not heuristic. Reference signature profiles are **not** hardcoded; the
caller supplies them (the COSMIC terms require a licence for commercial use of the SBS profiles, so they are not
bundled), so the unit is a *Framework* that performs the fit on user-supplied data.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

A mutational catalog is a non-negative vector d of mutation-type counts (96 channels for SBS). A reference
signature is a non-negative vector over the same channels describing one mutational process. Refitting
"considers that the signatures are known and the goal is to estimate their contributions given a mutational
catalogue," i.e. projecting the catalog onto the non-negative cone spanned by the signatures [1].

### 2.2 Core Model

**Cosine similarity** between two vectors A and B over n components [1][4]:

```
sim(A, B) = Σᵢ Aᵢ Bᵢ / ( √(Σᵢ Aᵢ²) · √(Σᵢ Bᵢ²) )
```

the dot product divided by the product of the Euclidean norms; the result lies in [0, 1] for non-negative
inputs (0 = independent/orthogonal, 1 = identical direction) [1].

**Signature fitting (NNLS)** [1][3]:

```
minₓ ‖ S · x − d ‖₂²   subject to   x ≥ 0
```

where S is the signature matrix (column j = signature j), d is the observed catalog, and x is the fitted
exposure vector. The reconstructed catalog is S·x (R = S·W in deconstructSigs notation [2]); coefficients
must be non-negative because "negative contributions make no biological sense" [2]. Exposures are normalised
into proportions ("the weights W are normalized between 0 and 1" [2]). The cosine similarity between d and
S·x is the reconstruction-quality measure; ≥ 0.95 indicates a successful reconstruction [1].

### 2.3 Penalised Refit and Decomposition (SigProfilerAssignment)

NNLS gives most signatures of a large reference set a small exposure. SigProfilerAssignment 1.1.6 therefore searches for a small composition
that explains the sample nearly as well. `AssignSignatures` does this for the samples, `DecomposeSignatures` for the de-novo signatures of an
extraction (each scaled to 5 000 mutations), and `DecomposeAndAssignSignatures` does what `sigProfilerExtractor()` does last:

1. refit the samples to the de-novo signatures (initial penalty 0);
2. decompose the de-novo signatures into the reference signatures, always with the penalties 0.05 and 0.01;
3. refit the samples to the references found, the background signatures and the novel signatures.

The error of a composition is e = ‖v − S·x‖ / ‖v‖ with the NNLS weights x of its signatures. The search:

1. **First pass (samples only).** Start with the NNLS fit of all signatures. Remove the signature whose loss raises e least, as long as the rise is at most
   `InitialRemovePenalty`. Add the background signatures to what is left. A decomposition starts with the background signatures alone.
2. **Round.** Complete the composition with the background signatures and with all members of every connected group that it touches. For each signature that is not in the
   composition: add it if e falls by more than `AddPenalty`; then remove signatures one by one, each time the one whose loss raises e least, while the rise is at most `RemovePenalty`. Background signatures are not removed.
3. Keep the trial with the smallest e. Repeat with its composition while e falls.
4. Scale the weights to the number of mutations and round them so that the sum is kept (`roundConserveSum`).

A de-novo signature is **novel** unless the cosine similarity of its mixture is above `NovelSignatureThreshold` (0.8). The reference applies the same threshold to the cosine similarity that the
composition had in the last round that ended with four signatures, if there was one.

| `SignatureAssignmentOptions` | Default | SigProfilerAssignment / SigProfilerExtractor |
|------------------------------|---------|-----------------------------------------------|
| `AddPenalty`, `RemovePenalty`, `InitialRemovePenalty` | 0.05, 0.01, 0.05 | `nnls_add_penalty`, `nnls_remove_penalty`, `initial_remove_penalty` |
| `NovelSignatureThreshold` | 0.8 | `new_signature_thresh_hold` |
| `BackgroundSignatures` | SBS1, SBS5 | `add_background_signatures` |
| `ConnectedSignatures` | SBS2/13, SBS7a–d, SBS10a/b, SBS17a/b | `connected_sigs` |
| `ExcludedSignatures` | none | `exclude_signature_subgroups`; the names of the 14 subgroups are in `SignatureSubgroups`, e.g. `SignatureSubgroups["Artifact_signatures"]` |
| `CollapseToSbs96` | true | `collapse_to_SBS96`; only for the overloads with channel labels |
| `HinderedSignatures`, `HinderedSignaturePenalty` | none, 1.5 | mm9, mm10 and mm39: e is multiplied by 1.5 when the signature at position 1 or 16 (0-based) of the list is added. These positions are SBS2 and SBS11 in the COSMIC list, but other signatures in the shorter list of the last refit |

**The label rules (background, connected and hindered signatures) are for SBS signatures only.** They go by name, so that the defaults change nothing for DBS, ID, CN and SV signatures; the
reference has no such rules for these classes either. Everything else in 2.3 is the same for every class.

**SBS-1536 and SBS-288.** The first refit uses all channels. For the decomposition and the second refit, signatures and catalogs are added up to 96 channels (`CollapseToSbs96`). With
`CollapseToSbs96 = false` all steps use all channels. The label rules then do not apply to the decompositions, as in the reference, but the background signatures are in the second refit.

**Refit to the reference signatures without extraction** (`cosmic_fit`): `AssignSignatures` with the reference signatures and the same defaults. `ExcludedSignatures` applies here too. In
`DecomposeAndAssignSignatures` it applies to the references, not to the de-novo signatures.

**Probabilities.** The probability that a mutation in channel c of sample s comes from signature k is S[c,k]·x[k,s] / Σⱼ S[c,j]·x[j,s] (`SignatureAssignment.GetMutationTypeProbabilities`; the reference writes
these to `*_MutationType_Probabilities.txt`). A row is NaN when no signature with mutations in the sample has the channel. `GetMutationProbabilities` gives each substitution the row of its channel
(`*_Mutation_Probabilities`); the substitutions come from `Build96ContextCatalog(...).Classified` or `Build1536ContextCatalog(...).Classified`.

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | sim(A,B) ∈ [0,1] for non-negative A,B | dot product ≤ product of norms (Cauchy-Schwarz); both non-negative [1] |
| INV-02 | sim(A,A) = 1 for any non-zero A | numerator = ‖A‖², denominator = ‖A‖² [1] |
| INV-03 | sim(A, k·B) = sim(A,B) for k>0 | cosine of an angle is scale-invariant [4] |
| INV-04 | every fitted exposure ≥ 0 | NNLS constraint x ≥ 0 [3] |
| INV-05 | ‖S·x − d‖² ≤ ‖d‖² | x = 0 is feasible, so the minimiser is no worse [1][3] |
| INV-06 | normalised exposures sum to 1 (Σ>0) else all 0 | division by Σ exposures [2] |
| INV-07 | NNLS = unconstrained LS when the latter is non-negative | no constraint is active [3] |

### 2.5 Comparison with Related Methods

| Aspect | NNLS active-set (this) | deconstructSigs greedy heuristic |
|--------|------------------------|----------------------------------|
| Objective | exact convex minimiser of ‖Sx−d‖², x≥0 [1][3] | iterative SSE reduction with a contribution threshold [2] |
| Determinism | deterministic, reproducible | heuristic forward-selection [2]; implemented as `FitSignaturesGreedy` |

The penalised refit of 2.3 lies between the two: exact NNLS for a composition, heuristic choice of the composition.

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `a`, `b` | `IReadOnlyList<double>` | required | vectors for cosine similarity | same length, non-empty |
| `catalog` | `IReadOnlyList<double>` | required | observed catalog d | length = signature channel count; non-negative |
| `signatures` | `IReadOnlyList<IReadOnlyList<double>>` | required | reference signatures S (one vector per signature) | ≥1 signature, equal-length, non-empty |
| `exposures` | `IReadOnlyList<double>` | required | per-signature weights for reconstruction | count = signature count |
| `countMatrix` | `IReadOnlyList<IReadOnlyList<double>>` | required (`AssignSignatures`, `DecomposeAndAssignSignatures`) | counts, one row per channel | as for `SelectRank` |
| `signatures`, `references`, `deNovo` | `IReadOnlyList<NamedSignature>` or `IReadOnlyList<LabelledSignatureColumn>` | required (2.3) | signatures with names | ≥ 1, same channels, names differ (also between `deNovo` and `references`); a de-novo signature is not negative and sums to 1 (rejected below 1/5000) |
| `options` | `SignatureAssignmentOptions?` | `null` = defaults of 2.3 | penalties and label rules | penalties ≥ 0 and finite, threshold in [0, 1] |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `Exposures` | `IReadOnlyList<double>` | NNLS solution x (per-signature contribution, ≥ 0) |
| `NormalizedExposures` | `IReadOnlyList<double>` | exposures / Σexposures (sum 1 when Σ>0, else all 0) |
| `Reconstruction` | `IReadOnlyList<double>` | S·x |
| `ReconstructionCosineSimilarity` | `double` | cosine similarity of d and S·x |
| `SignatureAttribution` | record | the three results of 2.3: `DeNovo`, `Decomposition`, `Decomposed` |
| `SignatureDecompositionResult` | record | per de-novo signature the shares of the references in percent, whether it is novel, and the errors of the mixture (`De_Novo_map_to_COSMIC_*.csv`); `Signatures` = references found in the order given, then the novel ones |
| `SignatureAssignment` | record | whole numbers of mutations per signature and sample (`*_Activities.txt`) and the fit of every sample (`*_Samples_Stats.txt`, `SampleFit` of ONCO-SIG-002 Appendix A); the probabilities of 2.3 come from its methods |
| `Channels` | `IReadOnlyList<string>` | of `SignatureDecompositionResult` and `SignatureAssignment`: the labels in the order of the weights when the input had labels, otherwise empty |

### 3.3 Preconditions and Validation

Null inputs throw `ArgumentNullException`. Empty / ragged / count-mismatched / dimension-mismatched inputs
throw `ArgumentException`. Vectors are indexed 0-based; channel order is the caller's responsibility (it must
be consistent between `catalog` and each signature). A zero-norm vector in `CosineSimilarity` yields 0.0
(division by zero is undefined; treated as no shared direction — the SigProfilerAssignment `cos_sim`
convention [6]; MutationalPatterns `cos_sim` would return NaN).

## 4. Algorithm

### 4.1 High-Level Steps

1. Validate inputs and the common channel count.
2. Solve `minₓ ‖S·x − d‖²`, `x ≥ 0` with the Lawson-Hanson active-set algorithm [3].
3. Reconstruct S·x and normalise exposures into proportions [2].
4. Compute the cosine similarity of d and S·x as the reconstruction-quality score [1].

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

Lawson-Hanson Algorithm NNLS [3][5] — a faithful port of the reference Fortran subroutines `NNLS`, `H12`
(Householder) and `G1`/`G2` (Givens) that `scipy.optimize.nnls` also implements. Maintain passive set P (free
variables) and zero set Z. Initialise x = 0; while Z ≠ ∅ and |P| < m: compute the dual vector w = Sᵀ(d − Sx)
over Z; pick the largest **positive** w_j (sign test, no absolute tolerance — stop when max w ≤ 0, the
Kuhn-Tucker conditions); apply the Householder transformation that triangularises column j and admit j only if
it is numerically independent of P (`(‖a_P,j‖ + 0.01·|pivot|) − ‖a_P,j‖ > 0`) **and** its proposed value
ztest > 0, otherwise set w_j = 0 and try the next candidate. The passive-set LS solution comes from the updated
QR factor (back-substitution), never from the normal equations. While any passive component ≤ 0, take the
bounded step `α = min −x_i/(z_i − x_i)` (i∈P, z_i ≤ 0), set x = x + α(z − x), move the zeroed indices back to Z
with Givens rotations that restore triangularity, and re-solve. The secondary-loop iteration limit is the
reference default 3·k; exceeding it throws `InvalidOperationException` (reference MODE = 3; scipy raises
`RuntimeError`).

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| CosineSimilarity | O(n) | O(1) | n = vector length |
| ReconstructCatalog | O(k·n) | O(n) | k signatures, n channels |
| AssignSignatures, per sample | at most k² NNLS fits per round and k² in the first pass | O(k·n) | k = #signatures |
| FitSignatures (NNLS) | O(k·n) per Householder/Givens update; ≤ min(n, k) passive columns, ≤ 3k secondary iterations | O(k·n) | k = #signatures, n = #channels |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [OncologyAnalyzer.Signatures.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Signatures.cs)

- `OncologyAnalyzer.CosineSimilarity(a, b)`: cosine similarity of two vectors. The values are not checked and not scaled, as in
  SigProfilerExtractor `cos_sim`: a NaN or infinite component gives NaN (0.0 when the other vector is all zero), components above about 1e154
  overflow when squared and give NaN, or 0.0 when the dot product stays finite, and a vector with all components below about 1e-162 counts as
  all zero. `FitSignatures` and the other callers reject NaN and infinite input before they call it.
- `OncologyAnalyzer.FitSignatures(catalog, signatures)`: NNLS refit → `SignatureFitResult`.
- `OncologyAnalyzer.ReconstructCatalog(signatures, exposures)`: S·x.
- `OncologyAnalyzer.SolveNonNegativeLeastSquares(double[,] A, double[] b, int maxIterations = 0)` (internal):
  the assembly's canonical Lawson-Hanson NNLS solver used by `FitSignatures` (and by `BootstrapExposures`).
- `OncologyAnalyzer.FitSignaturesGreedy(...)`: the deconstructSigs forward selection of §5.3 (vector, counts and
  label-keyed overloads) → `GreedySignatureFitResult`.
- `OncologyAnalyzer.FitSignatures(catalog, signatures, order)` and the label-keyed overloads of
  `NormalizeToTrinucleotideFrequencies` / `FitSignaturesGreedy` (`OncologyAnalyzer.SignatureCatalogs.cs`): the same
  fits on a catalog keyed by channel label.
- `OncologyAnalyzer.FitSignatures(catalog, columns)`, `FitSignaturesGreedy(counts, columns, ...)`,
  `DecomposeAndAssignSignatures(catalogs, deNovo, references, options)`, `DecomposeSignatures(deNovo, references, options)`,
  `AssignSignatures(catalogs, signatures, options)`, `RefitExposures(catalog, signatures, ...)` with `LabelledSignatureColumn`: catalog
  and signatures both have labels, e.g. those of `ReadSignatureMatrix`. The channels are aligned by label; a label that
  one side does not have is an `ArgumentException`. The channel vectors in the results are in ordinal order of the
  labels, for `FitSignaturesGreedy` in the order of `EnumerateSbs96Channels`.
- `OncologyAnalyzer.RefitExposures(catalog, signatures, refit, fitOptions)`: the sigminer fits (sum-constrained,
  likelihood, likelihood-ratio), documented with ONCO-SIG-003.
- `OncologyAnalyzer.DecomposeAndAssignSignatures(countMatrix, deNovo, references, options)`, `DecomposeSignatures(deNovo, references, options)`,
  `AssignSignatures(countMatrix, signatures, options)`, `NameDeNovoSignatures(signatures[, prefix])`, `SignatureSubgroups`: the algorithm of 2.3, in
  [OncologyAnalyzer.SignatureDecomposition.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.SignatureDecomposition.cs).

### 5.2 Current Behavior

The NNLS solver uses Householder QR updates (Lawson-Hanson); a candidate signature that is numerically
linearly dependent on the passive set (e.g. a duplicate column) is rejected and keeps exposure 0. NaN / ±∞ in
the catalog or signatures throw `ArgumentException` (the reference rejects non-finite input:
`np.asarray_chkfinite`). The solution is positively homogeneous: scaling d by c > 0 scales x by c (no absolute
tolerance), verified from 1e-12 to 1e12. Cross-checked against `scipy.optimize.nnls` on 500 randomised refits
to COSMIC v3.4 SBS subsets (max relative exposure difference 8.0e-15) and on the full 86-signature set. Reference signatures are supplied per call; nothing
is cached or hardcoded. No substring/pattern search is involved, so the repository suffix tree is **not
applicable** to this unit.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Cosine similarity sim = ΣAB / (√ΣA² · √ΣB²) [1][4].
- NNLS objective minₓ ‖S·x − d‖², x ≥ 0, solved by Lawson-Hanson active set [1][3].
- Reconstruction S·x and proportion normalisation of exposures [2].
- Reconstruction-quality cosine between d and S·x [1].

**deconstructSigs `whichSignatures` (greedy forward selection) — implemented as `FitSignaturesGreedy` (B23 WP7, F41):**

- Statement-by-statement port of deconstructSigs 1.9.0 `R/whichSignatures.R`, `R/internal.scripts.R` (`getError`, `findSeed`,
  `updateW_GR`) and `R/golden_section_search.R` [2]: strong-peak exclusion (signature >= 0.2 where tumor < 0.01), single-signature
  seed (initial weight 10), repeated best single-signature golden-section increment (range [-w, 100], tolerance 1e-6) until the
  relative error decrease is <= 1e-3, normalisation, `signature.cutoff` (default 0.06), `unknown = 1 - sum(weights)` (not
  renormalised), `signatures.limit`, `associated`, and `contexts.needed` / `tri.counts.method` (via
  `NormalizeToTrinucleotideFrequencies`). R's `sum()` long-double accumulation is emulated so the golden-section path is the reference's.
- `FitSignatures` (NNLS refit) is a different, deliberately separate estimator and is unchanged; the two are not interchangeable
  (the greedy heuristic prunes small contributions and reports an `unknown` remainder, NNLS returns the exact convex optimum).
- Oracle: the real R sources run under R 4.3 on 225 COSMIC-v2 (30 signatures) and 24 COSMIC-v3.4 (86 signatures) fits, weights to 1e-9.
- Deviations: input must be a fraction vector summing to 1 (R requires `round(sum, 1) == 1`, same rule) or raw counts via the counts
  overload; an empty candidate set after filtering throws `InvalidOperationException` (R raises an index error); the 78-channel DBS
  rule (`tri.counts.method` forced to default) is not needed because the library normalises SBS-96 only.

**SigProfilerAssignment 1.1.6 `spa_analyze` with `denovo_refit_option` and `decompose_fit_option` (2.3):**

- Port of `signature_decomposition`, `process_sample`, `add_signatures`, `remove_all_single_signatures`, `add_remove_signatures`, `roundConserveSum`, `probabilities` and `probabilities_per_mutation`, and of
  the option `cosmic_fit_option`, for SBS-96, SBS-288, SBS-1536, DBS-78, ID-83, CN-48 and SV-32.
- Classes, `cosmic_fit` and probabilities: compared with the unmodified `spa_analyze()` on 700 random cases, 70 for each of ten combinations of class and collapsing: 1 452 decompositions, 4 218 refitted samples,
  1 652 469 rows of probabilities per channel and 7 264 rows per mutation. Names, signatures, shares and numbers of mutations are the same; the probabilities differ by at most 6e-15. In 20 of the 4 218
  rows the exact L1 norm lies halfway between two values of three decimals and the order of summation decides (16 by the order of the
  channels, 4 by the matrix product): the last printed digit differs by one, and the relative L1 norm follows.
  120 further cases with the COSMIC v3.6 signatures for DBS, ID and CN gave no difference.
- Compared with the unmodified `spa_analyze()` on 3 000 random cases (mixtures of COSMIC v3.4 or artificial signatures, all options): 9 158 decompositions and 17 912 refitted samples. The
  signatures and the novel ones are the same in all of them. In 8 decompositions the shares differ by at most 0.02 points and in 3 samples one mutation is with another signature (next point).
- Two trials of a round can end with the same composition, one by adding and one by adding and removing, and then have equal errors but different rounding. The first trial counts; the reference
  goes through a Python `set`, whose order is not always ascending.
- Kept from the reference: when the first pass leaves nothing to add, the exposures of that pass are cut to whole numbers instead of rounded, so their sum can be below the number of mutations;
  a background signature is recognised by its exposure while signatures are removed, so another signature with the same exposure can be protected in its place.
- Kept from the reference (F193): with a negative weight in a signature, the rounding can leave only signatures that have no overlap with the sample. The first pass then has the relative L2 error 1, the add and remove
  step of the reference fails on NaN, and the rounded exposures of the first pass are the result.
- Counts that are not whole numbers: when a total ends in .5, the last bit of a sum decides to which side it is rounded, and the exposures can differ by a mutation or by the choice of a signature. The
  reference itself stops with `Mutation count not conserved` in 69 of 150 random cases with such totals; in the others 17 of 372 samples differ.
- Results where the reference stops with an error (`cosmic_fit` leaves a sample without mutations out): a sample without mutations, or without a channel in common with the signatures, has exposures of 0; a reference without a channel in common with a de-novo signature
  is passed over; when all references are background signatures, their fit is the composition.
- A novel signature that is called SBS1 or SBS5 is no background signature in the last refit. The reference treats it as one, but only if the other of the two is among the references found.
- For a novel signature the table of the reference shows only the signature itself with errors of 0; `SignatureDecomposition` has the composition that did not suffice.
- `cosmic_fit` stops when samples and signatures both have DBS, ID, CN, SV or SBS-1536 channels, until the caller sets `collapse_to_SBS96=False`, and it stops with a `KeyError` when subgroups are excluded for CN
  or SV signatures. `AssignSignatures` needs no such setting: only a catalog is added up, and only when the signatures have 96 channels. An excluded name that does not occur has no effect.
- `probabilities_per_mutation` writes nothing for a refit with 1536 channels; `GetMutationProbabilities` joins these by the five-base context. For DBS and ID the reference joins its files with the class of
  each mutation; here there is no such step, because the library does not classify DBS and ID mutations.

**Not implemented here:**

- The catalogs of DBS, ID, CN and SV mutations from variants or segments. Matrices of these classes from another program can be used in every step. The proposed units are ONCO-SIGDBS-001,
  ONCO-SIGID-001, ONCO-SIGCN-001 and ONCO-SIGSV-001 (`ALGORITHMS_CHECKLIST_V2.md`).
- The plots of SigProfilerAssignment.
- Bootstrap confidence intervals and de novo NMF extraction are separate units (`BootstrapExposures` ONCO-SIG-003 and
  `ExtractSignatures` ONCO-SIG-002 Appendix A, both implemented in this assembly); they are not part of `FitSignatures`.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Zero catalog d = 0 | exposures all 0; reconstruction 0; proportions all 0 | only feasible minimiser of ‖Sx‖², x≥0 [1][3] |
| Zero-norm vector in cosine | returns 0.0 | cosine undefined (÷0); no shared direction (Assumption) |
| Identical vectors | cosine = 1 | INV-02 [1] |
| Orthogonal vectors | cosine = 0 | dot product 0 [1] |
| Unconstrained LS coefficient < 0 | clamped to 0, refit on remaining set | active-set constraint [3] |
| Duplicate / collinear signature | first copy fitted, dependent copy exposure 0 | LH independence test [5] |
| Very small / very large catalog magnitude | exposures scale linearly (no absolute cut-off) | sign test w_j > 0 [5] |
| NaN / ±∞ input | `ArgumentException` | scipy `asarray_chkfinite` [5] |
| null / empty / dimension mismatch | `ArgumentNullException` / `ArgumentException` | input validation |

### 6.2 Limitations

The penalised search is a heuristic; it can miss the best small composition. The penalties apply to the error relative to the sample, so in a sample with few mutations noise can make
a signature worth adding.

Reference signatures must be supplied by the caller (not bundled). The NNLS solver targets small signature
counts (dense k×n working copy); it is not tuned for thousands of signatures. Collinear signatures make the
decomposition non-unique; the solver returns one minimiser. No statistical uncertainty (confidence intervals)
is produced here.

## 7. Examples and Related Material

### 7.1 Worked Example

**Numerical walk-through:** S = [[1,1],[0,1]] (sig1 = [1,0] over channels, sig2 = [1,1]), d = [0,1].
Unconstrained normal equations give x = [−1, 1]; x₁ < 0 ⇒ clamp sig1 to 0 and refit sig2 alone:
x₂ = ([1,1]·[0,1]) / ([1,1]·[1,1]) = 1/2. NNLS solution = [0, 0.5]; reconstruction = [0.5, 0.5].

**API usage example:**

```csharp
var catalog = new double[] { 3, 5 };
var signatures = new IReadOnlyList<double>[] { new double[] {1,0}, new double[] {0,1} };
var fit = OncologyAnalyzer.FitSignatures(catalog, signatures);
// fit.Exposures == [3, 5]; fit.ReconstructionCosineSimilarity == 1.0
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [OncologyAnalyzer_FitSignatures_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_FitSignatures_Tests.cs) — covers INV-01..INV-07
- Tests: [OncologyAnalyzer_GreedyFit_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_GreedyFit_Tests.cs) — the 249 fits of the real deconstructSigs R functions
- Tests: [OncologyAnalyzer_SignatureDecomposition_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_SignatureDecomposition_Tests.cs) — 2.3 against the executed `spa_analyze()`
- Tests: [OncologyAnalyzer_SignatureChainOracle_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_SignatureChainOracle_Tests.cs) — the refit inside the chain, against scipy `nnls` and sigminer `sig_fit`
- Evidence: [ONCO-SIG-002-Evidence.md](../../../docs/Evidence/ONCO-SIG-002-Evidence.md)
- Related algorithms: [SBS96 Trinucleotide Context Catalog](./SBS96_Trinucleotide_Context_Catalog.md)

## 8. References

1. Blokzijl F, Janssen R, van Boxtel R, Cuppen E. 2018. MutationalPatterns: comprehensive genome-wide analysis of mutational processes. Genome Medicine 10:33. https://pmc.ncbi.nlm.nih.gov/articles/PMC5922316/
2. Rosenthal R, McGranahan N, Herrero J, Taylor BS, Swanton C. 2016. deconstructSigs. Genome Biology 17:31. https://pmc.ncbi.nlm.nih.gov/articles/PMC4762164/
3. Lawson CL, Hanson RJ. 1974. Solving Least Squares Problems, Ch. 23 (active-set NNLS). Prentice-Hall. https://en.wikipedia.org/wiki/Non-negative_least_squares
4. Pan W, Wang X. 2020. iMutSig: a web application to identify the most similar mutational signature. https://pmc.ncbi.nlm.nih.gov/articles/PMC7702159/
5. Lawson CL, Hanson RJ. NNLS / H12 / G1 Fortran (1973, rev. 1995 SIAM reprint), as distributed with SciPy: https://raw.githubusercontent.com/scipy/scipy/v1.5.0/scipy/optimize/__nnls/nnls.f ; C translation https://raw.githubusercontent.com/scipy/scipy/v1.17.1/scipy/optimize/__nnls.c ; wrapper `scipy/optimize/_nnls.py` (SciPy 1.17.1).
6. MutationalPatterns `fit_to_signatures.R` (pracma::lsqnonneg per sample) and `cos_sim.R`: https://raw.githubusercontent.com/UMCUGenetics/MutationalPatterns/master/R/ ; SigProfilerAssignment `decompose_subroutines.py` `cos_sim` (returns 0.0 for a zero-sum vector); COSMIC v3.4 SBS GRCh37 reference file from SigProfilerAssignment.
