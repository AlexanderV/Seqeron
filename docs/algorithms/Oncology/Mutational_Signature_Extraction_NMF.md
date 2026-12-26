# De-novo Mutational-Signature Extraction via NMF

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology |
| Test Unit ID | ONCO-SIG-002 |
| Related Projects | Seqeron.Genomics.Oncology |
| Implementation Status | Production |
| Last Reviewed | 2026-12-26 (B23 review, SVD-based start values, correlation distance, decomposition into reference signatures) |

## 1. Overview

De-novo mutational-signature extraction discovers the latent mutational signatures operative across a cohort
directly from a mutation-count matrix, without any reference catalog. Given a non-negative matrix V of mutation
counts (channels × samples — e.g. the 96 SBS trinucleotide channels) and a number of signatures k, it factorises
V ≈ W·H with W ≥ 0 (the signatures, channels × k) and H ≥ 0 (their per-sample exposures, k × samples) using
Non-negative Matrix Factorization (NMF) [1][3]. The caller may pick either the squared-Euclidean (Frobenius)
objective or the Kullback-Leibler / Poisson objective (the one SigProfiler uses) [1][5]. The rank k may be
supplied directly or chosen automatically by the SigProfiler/Brunet model-stability procedure — many NMF
restarts summarised by the cophenetic correlation of the consensus matrix and per-signature silhouette stability
plus reconstruction error [6][5]. Extracted signatures can be labelled against a caller-supplied reference set
(e.g. COSMIC) by cosine similarity [5]. This is the complementary operation to signature *refitting*
(`FitSignatures`), which takes reference signatures as input and solves only for exposures. NMF is a non-convex
heuristic that converges to a local optimum dependent on initialisation; every entry point is deterministic for a
fixed seed.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Somatic mutations in a tumour are the cumulative imprint of the mutational processes active during its
evolution. Alexandrov et al. (2013) framed the recovery of these processes as a *blind source separation*
problem: each sample's mutation spectrum is a non-negative mixture of a small number of latent signatures, and
NMF separates the mixture into the signatures (sources) and their per-sample contributions (mixing weights) [3].
Single-base substitutions are classified into 96 channels (6 substitution types × 4 5′ bases × 4 3′ bases) [4].

### 2.2 Core Model

NMF approximates a non-negative matrix V (m channels × n samples) as a product of two non-negative factors of
inner dimension k [1]:

```
V ≈ W · H,   W ≥ 0 (m × k),   H ≥ 0 (k × n)
```

The columns of W are the k signatures; the rows of H are their exposures across the n samples. The factors
minimise the squared Euclidean (Frobenius) objective [1][2]:

```
F(W, H) = ‖V − W·H‖²_F = Σ_{i,μ} (V_{iμ} − (W·H)_{iμ})²
```

Lee & Seung (2001) give multiplicative update rules that leave the objective non-increasing (their Theorem 1) [1]:

```
H_aμ ← H_aμ · (Wᵀ V)_aμ / (Wᵀ W H)_aμ
W_ia ← W_ia · (V Hᵀ)_ia / (W H Hᵀ)_ia
```

Each update is a ratio applied element-wise to the current factor, which preserves non-negativity and, when
V = W·H exactly, becomes a matrix of ones (a fixed point) [2]. The signatures (columns of W) are L1-normalised
so each sums to 1 — a probability distribution over the channels, per the COSMIC / SigProfiler convention — with
the removed scale absorbed into H so that W·H is unchanged [3][4].

**Kullback-Leibler / Poisson objective.** Lee & Seung also give the generalized KL divergence objective and its
update rules (their Theorem 2) [1]; this is the objective SigProfiler optimises for mutational signatures [5]:

```
D(V‖WH) = Σ_{i,μ} ( V_{iμ} log(V_{iμ}/(WH)_{iμ}) − V_{iμ} + (WH)_{iμ} )
H_aμ ← H_aμ · ( Σ_i W_ia V_iμ/(WH)_iμ ) / ( Σ_i W_ia )
W_ia ← W_ia · ( Σ_μ H_aμ V_iμ/(WH)_iμ ) / ( Σ_μ H_aμ )
```

D(V‖WH) is monotonically non-increasing under these updates (Theorem 2) [1]. The caller selects Frobenius vs KL.

**Start values (`NmfInitialization`, SigProfilerExtractor `nmf_init`).** The default is uniform random numbers. The NNDSVD starts (Boutsidis &
Gallopoulos 2008 [9]) come from the singular value decomposition V = Σ s_j u_j v_jᵀ. With x⁺ = max(x, 0) and x⁻ = max(−x, 0), component 1 is √s₁·u₁⁺ and √s₁·v₁⁺.
Component j > 1 takes the pair (u_j⁺, v_j⁺) or (u_j⁻, v_j⁻), whichever has the larger product of norms, scaled to unit norm and multiplied by √(s_j·‖u‖‖v‖). Components beyond
the smaller dimension of V stay 0. What happens to the zeros depends on the variant:

| `NmfInitialization` | `nmf_init` | Zeros in W and H |
|---------------------|------------|------------------|
| `Random` (default) | `random` | none |
| `Nndsvd` | `nndsvd` | raised to 1e-12 (`NmfEpsilon`), because a multiplicative update cannot move a 0; the reference raises all values to 1e-16 after every update instead |
| `NndsvdAverage` | `nndsvda` | mean of V |
| `NndsvdRandom` | `nndsvdar` | uniform random numbers below mean(V)/100 |
| `NndsvdMinimum` | `nndsvd_min` | as `NndsvdRandom`, then all values below the smallest positive cell of V are raised to it |

The sign of a pair (u_j, v_j) is arbitrary and differs between SVD programs. For j > 1 it does not matter, except that the pair with the positive parts is taken
when both products are equal. For j = 1 it matters if u₁ or v₁ has values of both signs. That needs a zero in V, because the first pair of a positive matrix has one sign (Perron–Frobenius).
The replicates in `SelectRank` have no zeros (floor 1e-4).

**Automatic rank selection (SigProfilerExtractor; Brunet 2004).** Samples without mutations are removed first
(`check_input_samples`), and both ends of the rank range are lowered to the number of samples left. For each candidate rank k, `runs` NMF replicates
are made as in `sigpro.py` / `pnmf`: multinomial bootstrap of every sample, cells floored at 1e-4, sample
normalisation (`gmm` cutoff = default, `100X`, `log2`, `none`, or a manual cutoff), NMF from the chosen start. The runs × k
replicate signatures are partitioned into k clusters with one signature per replicate and cluster
(`reclustering`: Hungarian assignment on cosine distance to the centroids, centroids = cluster means, repeated until
the average silhouette stops changing, at most 10 updates; best of 50 random restarts, `cluster_converge_*`). A
cluster's **stability** is its mean silhouette width (Rousseeuw 1987, cosine distance), rounded to 3 decimals; rank 1 has stability 1.0 by
the `silhouette_stability` convention. With `clusteringDistance: SignatureDistance.Correlation` (`clustering_distance="correlation"`) the centroid assignment and the silhouettes use
1 − Pearson correlation instead of the cosine distance. The cluster means are the consensus signatures S; every original sample is
refitted to them by NNLS, scaled to its mutation count and rounded (`fit_signatures_pool`), which gives the exposures E and the relative L2
error of the sample (`L2_Norm_%`). Signatures are ordered by their number of mutations (row sums of E), descending. S and E are the solution of the rank;
its relative error is ‖V − S·E‖_F / ‖V‖_F (`Matrix Frobenius%`). `stabVsRError` then picks the rank: stable = average ≥ 0.80, minimum ≥ 0.20, sum
≥ 1.0 (average and minimum of the rounded stabilities, rounded again to 2 decimals); starting from the largest stable rank, smaller candidates of at least equal
average stability are walked down while their per-sample errors are not significantly worse (`ranksums` p &lt; 0.05
and higher median); the last rank before a worsening is selected. `exome: true` (`exome=True`) replaces 0.05 by 1.0, so that
a higher median is enough unless p is exactly 1; `allowStabilityDrop: true` (`allow_stability_drop=True`) lets the walk visit every stable rank below the
largest one, also those with a lower average stability. The Brunet consensus matrix (mean connectivity
of argmax-metagene assignments) and its **cophenetic correlation** (Pearson correlation of 1 − consensus with the
cophenetic distances of average-linkage clustering, R `hclust` / `NMF::cophcor`) are reported per rank as a
diagnostic; they do not enter the SigProfiler rank rule [6][5].

Every solution also carries the spread of the replicates. `SignatureStandardErrors` and `ExposureStandardErrors` are the sample standard
deviation over the `runs` members of a cluster divided by √runs (`scipy.stats.sem`, `reclustering`): for the signatures of the replicates, and for their
activities, i.e. the H of each replicate scaled back to the sample totals of that replicate and rounded to whole numbers (`denormalize_samples`). They describe
the replicate factorisations; the exposures E themselves come from the refit. `Replicates` holds, for every replicate, how well W·H fits the matrix the NMF was given
(`replicate_diagnostics`: means over the samples of L1, L1 %, L2, L2 %, Kullback-Leibler divergence and Pearson correlation) and the number of iterations until convergence.

`SampleFits` holds, for every sample, how well S·E fits its counts (`calculate_similarities` on the original matrix). The values have the rounding of the reference:

| Property | Value for counts v and reconstruction r | Rounding |
|----------|------------------------------------------|----------|
| `TotalMutations` | Σ v | none |
| `CosineSimilarity` | v·r / (‖v‖ ‖r‖) | 3 decimals |
| `L1Norm`, `RelativeL1Norm` | Σ abs(v − r), and the same in percent of Σ v | 3 decimals; the percentage is computed from the rounded norm and rounded to 3 decimals |
| `L2Norm`, `RelativeL2Norm` | ‖v − r‖, and the same in percent of ‖v‖ | the same |
| `KullbackLeiblerDivergence` | Σ p ln(p/q) with p = v/Σv and q = r/Σr (`scipy.stats.entropy`); 1000 when it is infinite | 5 decimals |
| `Correlation` | Pearson correlation of v and r; NaN when one of them is constant | 3 decimals |

The summary over the samples, `RankStability.SampleFits`, has the columns that `stabVsRError` writes behind the stabilities: median and maximum of L1 % and L2 % (2 decimals; the reference calls
the medians `Mean Sample L1%` and `Mean Sample L2%`), mean and maximum of the divergence (4 decimals) and of the cosine distance 1 − cosine (3 decimals), and mean and minimum of the correlation
(3 decimals). Undefined values are left out, as pandas does.

**Reference matching.** Each extracted signature is labelled with the caller-supplied reference signature of
maximal cosine similarity (first reference on ties), as MutationalPatterns `rename_nmf_signatures` does before it
applies its 0.85 cutoff; the caller applies any cutoff to the returned cosine. By default it is not a one-to-one
assignment. SigProfilerExtractor's decomposition of a signature into several references is `DecomposeSignatures`; with the refit of the samples it is described in
[Mutational_Signature_Fitting](Mutational_Signature_Fitting.md) §2.3. With `oneToOne: true` the pairing is
SigProfilerExtractor's `subroutines.evaluation` (cosine-distance matrix, `scipy.optimize.linear_sum_assignment`,
Hungarian method, smaller set as rows): no reference is used twice, surplus extracted signatures get
`ReferenceIndex = -1` and cosine NaN. The solver is a port of SciPy's (`rectangular_lsap.cpp`, Crouse 2016 [8]) and resolves equal costs as SciPy does;
the clustering of the replicates uses the same one.

**Shared statistics.** The cophenetic correlation calls the canonical `StatisticsHelper.PearsonCorrelation`
(two-pass; zero variance gives NaN, the perfect-consensus 1.0 convention is applied by the caller), and the
`ranksums` p-value takes its midranks from `StatisticsHelper.AverageRanks` (O(n log n), equals
`scipy.stats.rankdata("average")`), replacing the former O(n²) count per value.

**Trinucleotide-frequency normalisation (`tri.counts.method`).** `NormalizeToTrinucleotideFrequencies` ports
deconstructSigs 1.9.0 `getTriContextFraction` (`R/normalize.data.R`): channel × factor of its trinucleotide, rows
rescaled to sum 1; `Default` (1), `Exome` (1/exome count), `Genome` (1/genome count), `ExomeToGenome`
(genome/exome), `GenomeToExome` (exome/genome) or a caller-supplied factor table. The count tables
`ExomeTrinucleotideCounts` / `GenomeTrinucleotideCounts` are the 32 values of `data/tri.counts.{exome,genome}.rda`
dumped with R. Verified against R running the real function (5 Poisson catalogs × 5 methods + a custom table,
≤ 1e-15). A zero weighted total throws (R returns NaN).

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-NMF-01 | The catalog is a non-negative linear mixture of k signatures | If the true rank ≠ k, the factorisation under/over-fits; signatures blend or split |
| ASM-NMF-02 | Noise model = the chosen objective (Frobenius squared-error or KL/Poisson) | The KL objective matches count data with low totals; Frobenius assumes additive Gaussian-like error |
| ASM-NMF-03 | The start values lead to a useful local optimum | NMF is non-convex; a poor start can stall at a worse local minimum. `Nndsvd` and `NndsvdAverage` always give the same start for a matrix, so more replicates do not help without resampling |
| ASM-NMF-04 | Consensus clustering = argmax-metagene assignment + average-linkage cophenetic distance (R `hclust` tie order) | Diagnostic only; tied consensus distances give different cophenetic values under other tie rules (scipy differs from R on 58 of 300 tied test matrices) |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-NMF-01 | W ≥ 0 and H ≥ 0 throughout | Multiplicative updates scale non-negative factors by non-negative ratios [1][2] |
| INV-NMF-02 | Each signature (column of W) sums to 1 after normalisation | Explicit L1 column-normalisation; scale absorbed into H [3][4] |
| INV-NMF-03 | The selected objective (‖V − WH‖²_F or D(V‖WH)) is non-increasing across iterations | Lee & Seung (2001) Theorems 1 & 2 [1] |
| INV-NMF-04 | Exactly factorable V = W₀·H₀ ⇒ residual → 0 at convergence | All-ones multiplicative factor at the V = WH fixed point [2] |
| INV-NMF-05 | Determinism for a fixed seed (incl. the derived per-run seed sequence in rank selection) | Seeded RNG initialisation; deterministic update arithmetic |
| INV-NMF-06 | Rank 1 ⇒ cophenetic correlation = 1.0 | k = 1 ⇒ all samples in one cluster ⇒ all-ones consensus [6] |
| INV-NMF-07 | Cosine match of a positively-scaled/exact copy of a reference is that reference, cosine 1.0 | Cosine is scale-invariant [5] |

NMF is **non-convex**: the updates only guarantee a *local* minimum, not the global one [2]. Recovery of planted
ground truth (up to a permutation of the k signatures and a positive rescaling between W and H) is therefore only
guaranteed for data that was generated by a non-negative factorisation and, in general, only when that
factorisation is essentially unique (e.g. under a separability / pure-pixel condition).

### 2.5 Comparison with Related Methods

| Aspect | De-novo NMF extraction (`ExtractSignatures`) | NNLS refitting (`FitSignatures`) |
|--------|-----------------------------------------------|----------------------------------|
| Signatures | Discovered from the data (output) | Supplied by caller (input) |
| Unknowns | Both W (signatures) and H (exposures) | Only exposures x |
| Convexity | Non-convex (local optimum, init-dependent) | Convex (unique NNLS minimiser) |
| Input | Count matrix V (channels × samples) | One catalog d + reference signatures S |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `countMatrix` | `IReadOnlyList<IReadOnlyList<double>>` | required | Matrix V: one row per channel, each a vector over samples (`V[channel][sample]`) | non-null, rectangular, finite, ≥ 0; ≥ 1 channel and ≥ 1 sample |
| `rank` | `int` | required | Number of signatures k to extract | 1 ≤ k ≤ channel count |
| `objective` | `NmfObjective` | `Frobenius` (extract) / `KullbackLeibler` (`SelectRank`) | Frobenius or KL/Poisson update variant | enum |
| `maxIterations` | `int` | `10_000` | Max multiplicative-update iterations | > 0 |
| `tolerance` | `double` | `1e-10` | Relative-improvement convergence stop | ≥ 0, not NaN |
| `initialization` | `NmfInitialization` | `Random` | Start values of W and H, see 2.2 | enum |
| `clusteringDistance` | `SignatureDistance` | `Cosine` (`SelectRank`) | Distance between replicate signatures: `Cosine` or `Correlation` | enum |
| `seed` | `int` | `42` | RNG seed (base seed for the derived per-run sequence in `SelectRank`) | any |
| `minRank`,`maxRank` | `int` | required (`SelectRank`) | Candidate-rank range; both are lowered to the number of samples with mutations | 1 ≤ minRank ≤ maxRank ≤ channels |
| `runs` | `int` | `20` (`SelectRank`; SigProfilerExtractor uses 100) | NMF replicates per candidate rank | ≥ 2 (≥ 1 when rank 1 is the only one evaluated) |
| `stream` | `RandomStream` | `DotNet` (`SelectRank`) | Random stream of resampling and starts; `NumPyPcg64Dxsm` = SigProfilerExtractor | seed ≥ 0 for a NumPy stream |
| `resample`, `combinedStability`, `normalization` | `bool`, `double`, `NmfMatrixNormalization` | `true`, `1.0`, `GaussianMixture` (`SelectRank`) | SigProfilerExtractor `resample`, `combined_stability`, `matrix_normalization` | combined ∈ [0, 2] |
| `manualCutoff` | `long?` | none (`SelectRank`) | Samples with more mutations are scaled down to this number, in place of `normalization` (SigProfilerExtractor `matrix_normalization=5000`) | > 0; `normalization` left at its default |
| `exome` | `bool` | `false` (`SelectRank`) | Rank-sum threshold 1.0 instead of 0.05 (SigProfilerExtractor `exome=True`) | — |
| `allowStabilityDrop` | `bool` | `false` (`SelectRank`) | The walk also visits stable ranks with a lower average stability than the largest stable rank (SigProfilerExtractor `allow_stability_drop=True`) | — |
| `stabilityThreshold` | `double` | `0.80` (`SelectRank`) | Min acceptable average stability | [0, 1] |
| `minStability` | `double` | `0.20` (`SelectRank`) | Min acceptable per-signature stability | [0, 1] |
| `extractedSignatures`,`referenceSignatures` | `IReadOnlyList<IReadOnlyList<double>>` | required (`MatchToReferenceSignatures`) | Signatures to label / reference set | non-empty, equal channel count |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `Signatures` | `IReadOnlyList<IReadOnlyList<double>>` | k signatures, each a channel vector L1-normalised to sum to 1 |
| `Exposures` | `IReadOnlyList<IReadOnlyList<double>>` | k × samples exposure matrix (`H[j][s]`), non-negative |
| `FinalResidual` | `double` | Final value of the selected objective (‖V − W·H‖²_F, or D(V‖WH) for KL) |
| `Iterations` | `int` | Number of multiplicative-update iterations performed |
| `ObjectiveHistory` | `IReadOnlyList<double>` | Per-iteration objective value (non-increasing) |
| `RankSelectionResult.SelectedRank` | `int` | Auto-selected k (SigProfilerExtractor `stabVsRError` walk; smallest candidate when no rank is stable) |
| `RankSelectionResult.PerRank` | `IReadOnlyList<RankStability>` | Diagnostics per rank, see below |
| `RankSelectionResult.Solutions` | `IReadOnlyList<RankSolution>` | Per rank: consensus `Signatures`, `Exposures` (signature × sample, whole numbers) of the original matrix, `SignatureStabilities` and `SampleRelativeL2Errors` (percent) |
| `RankSolution.SignatureStandardErrors`, `.ExposureStandardErrors` | `IReadOnlyList<IReadOnlyList<double>>` | Standard errors over the replicates (`*_Signatures_SEM_Error.txt`, `*_NMF_Activities_SEM_Error.txt`, printed there with 3 significant digits), arranged like `Signatures` and `Exposures`; NaN with one replicate |
| `RankSolution.Replicates` | `IReadOnlyList<ReplicateFit>` | One row of `*_NMF_Convergence_Information.txt` per replicate (rounded to 3 decimals there) |
| `RankSolution.SampleFits` | `IReadOnlyList<SampleFit>` | One row of `*_Samples_stats.txt` per sample: how well S·E fits the counts, see 2.2. `SampleRelativeL2Errors` is its `RelativeL2Norm` |
| `RankSelectionResult.GetSelectedSolution()` | `RankSolution` | The solution of `SelectedRank` |
| `Channels` (of `SignatureExtractionResult` and `RankSelectionResult`), `GetLabelledSignatures()` | `IReadOnlyList<string>`, `IReadOnlyList<LabelledSignatureColumn>` | Only when the catalogs had labels: the labels in the order of the vectors, and the signatures (of the selected rank) with labels and the names of the reference: `SBS96A`, `SBS96B`, ... for 96 channels, otherwise by the number of channels `SBS288A`, `SBS384A`, `SBS1536A`, `SBS4608A`, `DBS78A`, `ID83A`, `CNV48A`, `SV32A`, and e.g. `CH100A` for 100 channels; without labels `Channels` is empty and the method throws `InvalidOperationException` |
| `RankSelectionResult.SampleIndices` | `IReadOnlyList<int>` | Column of `countMatrix` behind each sample of the solutions; samples without mutations do not occur |
| `SignatureMatch` | record | Per extracted signature: best reference index + cosine similarity |

`RankStability` has two error values that are easy to mix up:

| Field | Meaning | SigProfilerExtractor |
|-------|---------|----------------------|
| `RelativeFrobeniusError` | 100·‖V − S·E‖_F/‖V‖_F of the returned solution against the original matrix, in percent | `Matrix Frobenius%` (rounded to 2 decimals there) |
| `MeanReconstructionError` | Mean over the replicates of the final NMF objective against the replicate matrix (resampled, floored, normalised), in the unit of the objective | not reported |
| `MedianSampleRelativeL2Error` | Median of `SampleRelativeL2Errors`; enters the rank choice | `Mean Sample L2%` (a median in spite of its name) |
| `AverageStability`, `MinimumStability` | Mean and minimum of `SignatureStabilities` | `Stability (Avg Silhouette)`, `Minimum Stability` (rounded to 2 decimals there) |
| `RankSumPValue` | p-value of the comparison made in the walk, NaN if none | `P-value` |
| `SampleFits` | Median and maximum, or mean and maximum or minimum, of the sample fits | `Mean Sample L1%` to `Minimum Correlation` |
| `CopheneticCorrelation` | Brunet consensus diagnostic | not reported |

### 3.3 Preconditions and Validation

Inputs are 0-based. The count matrix must be non-null, have at least one channel (row) and one sample (column),
be rectangular (all rows share the sample count), and contain only finite, non-negative entries; otherwise
`ArgumentException` (or `ArgumentNullException` for null matrix/rows) is thrown. `rank` must be in `[1, channels]`;
`maxIterations` must be > 0; `tolerance` must be ≥ 0 (NaN is rejected). `SelectRank` needs at least one sample with mutations, and with `Log2` a total of at
least 1 in each of them. The method has no notion of a DNA alphabet — channels are
opaque indices, so any channel layout (SBS-96 or otherwise) is accepted.

## 4. Algorithm

### 4.1 High-Level Steps

1. Validate the count matrix and parameters; copy V into a dense jagged array.
2. Initialise W (channels × k) and H (k × samples) with seeded non-negative random values floored above zero, or with an NNDSVD start (2.2).
3. Repeat up to `maxIterations`:
   a. Update H: `H ← H ⊙ (WᵀV) ⊘ (WᵀWH)`.
   b. Update W: `W ← W ⊙ (VHᵀ) ⊘ (WHHᵀ)`.
   c. Record the objective ‖V − WH‖²_F; stop early when its relative decrease < `tolerance`.
4. L1-normalise each signature column of W to sum to 1, absorbing the scale into the matching row of H.
5. Return signatures (column-major → per-signature vectors), exposures, final residual, iteration count, history.

For the **KL/Poisson** objective, steps 3a/3b use the Theorem-2 updates and the objective recorded is D(V‖WH).

For **automatic rank selection** (`SelectRank`): for each k in [minRank, maxRank] build `runs` replicate matrices
(bootstrap, floor, normalise), run the above NMF on each with a derived seed, accumulate the Brunet consensus
matrix, partition-cluster the replicate signatures (Hungarian + silhouette, 50 restarts), refit all samples to the
consensus signatures and record the exposures and per-sample L2 errors; then apply the `stabVsRError` rank choice described in 2.2.

For **reference matching** (`MatchToReferenceSignatures`): for each extracted signature, compute its cosine
similarity to every reference and emit the index + cosine of the maximum.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

- **Denominator floor:** the update denominators (WᵀWH, WHHᵀ) and the random initialisation are floored by
  `NmfEpsilon = 1e-12` to avoid 0/0 when a row/column collapses to zero [2]. The NNDSVD starts have the same floor.
- **NNDSVD:** a component whose product of norms is at most 1e-6 stays 0, and 1e-6 is added to a norm before dividing by it (`nndsvd.py`).
  A singular value that is 0 within the rounding error has vectors of 0 (`SingularValueDecomposition`; F194: in small matrices without full rank some of these values had vectors that were not orthogonal).
- **Convergence test:** relative improvement `(prevObjective − objective) / max(prevObjective, 1)`; the objective
  is non-increasing (INV-NMF-03), so the decrease is non-negative. With the `Nndsvd` start the test does not end the iterations while a value below 1e-6 of the largest
  one of its factor grows by more than 0.1 % per iteration: such a value was a zero of the start, it does not change the objective yet, but it will. The reference has a minimum
  number of iterations (10 000) instead.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| One iteration | O(m·k·n) | O(m·n) | dense W·H product dominates; m = channels, k = rank, n = samples |
| Full extraction | O(I·m·k·n) | O(m·n + m·k + k·n) | I = iterations to convergence (≤ maxIterations) |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [OncologyAnalyzer.Signatures.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Signatures.cs)

- `OncologyAnalyzer.ExtractSignatures(countMatrix, rank, [objective], maxIterations, tolerance, seed, [initialization])`: de-novo
  NMF extraction; the original 5-arg overload (Frobenius) is preserved and now delegates to the objective overload.
- `OncologyAnalyzer.NmfObjective`: `Frobenius` (Theorem 1) or `KullbackLeibler` (Theorem 2 / Poisson).
- `OncologyAnalyzer.SelectRank(countMatrix, minRank, maxRank, …)`: automatic rank selection; returns
  `RankSelectionResult` with the diagnostics (`RankStability`) and the signatures and exposures (`RankSolution`) of every rank.
- `OncologyAnalyzer.MatchToReferenceSignatures(extracted, references)`: cosine matching → `IReadOnlyList<SignatureMatch>`.
- `OncologyAnalyzer.DecomposeAndAssignSignatures(countMatrix, deNovo, references, options)`: the step after the extraction, decomposition and
  refit of the samples; see [Mutational_Signature_Fitting](Mutational_Signature_Fitting.md) §2.3.
- `ExtractSignatures`, `SelectRank`, `MatchToReferenceSignatures` and `DecomposeAndAssignSignatures` for catalogs and signatures with channel labels
  ([OncologyAnalyzer.SignatureCatalogs.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.SignatureCatalogs.cs), F176): they build the
  matrix with the channels in ordinal order of the labels and call the overloads above. All catalogs and signatures must have the same labels.
- `NmfInitialization` and its SVD: [OncologyAnalyzer.NmfInitialization.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.NmfInitialization.cs),
  [SingularValueDecomposition.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Infrastructure/SingularValueDecomposition.cs).
- `OncologyAnalyzer.SignatureExtractionResult`: the extraction result record.

### 5.2 Current Behavior

Extraction runs at a caller-specified rank, or k is chosen automatically by `SelectRank`. `SelectRank` already returns the signatures and exposures of the
chosen rank; `ExtractSignatures` at that rank is another, single factorisation without resampling and gives other values. The caller picks the
objective: Frobenius (default for `ExtractSignatures`, byte-for-byte unchanged from the original implementation)
or KL/Poisson (default for `SelectRank`, the SigProfiler choice). `FinalResidual`/`ObjectiveHistory` report the
selected objective's value. The signatures returned are L1-normalised (sum to 1); the exposures absorb the
per-signature scale, so reconstructing W·H reproduces V up to the convergence residual. The solver ends at the
relative-change tolerance (1e-10) or at the iteration limit (10 000), often at the limit and in both cases possibly
before full stationarity; `Iterations == maxIterations` shows that the tolerance was not reached. Measured on seven
planted 96 × 24 matrices, one for each rank and objective, against up to 50 000 iterations with `tolerance = 0`: the tolerance ended the run for Frobenius with rank 2 and 3
(3 468 and 2 946 iterations), the limit for Frobenius with rank 4 to 7 and Kullback-Leibler with rank 7. The worst
cosine between the signatures of both runs was 0.9871 (Frobenius, rank 5) and 0.9880 (Kullback-Leibler, rank 7), and
the long run was closer to the planted signatures only for rank 6, by 0.0009 (rank 5: 0.9354 against 0.9426), so the
defaults stay as they are. For exact-reconstruction / planted-recovery verification the tests drive convergence with `tolerance = 0`.
`SelectRank` uses a deterministic per-(rank, run) derived seed so the whole procedure is reproducible. No
substring search/matching is involved (signature "matching" is numeric cosine similarity, not text search), so
the repository suffix tree is not applicable.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- V ≈ W·H non-negative factorisation with W = signatures, H = exposures [1][3].
- Lee & Seung (2001) Theorem 1 Frobenius and Theorem 2 KL/Poisson multiplicative updates for W and H [1][2][5].
- Monotone non-increase of the selected objective (‖V − WH‖²_F or D(V‖WH)) across iterations [1].
- L1 column-normalisation of signatures to a probability distribution over channels [3][4].
- Brunet (2004) consensus matrix + cophenetic correlation coefficient (R `hclust` average linkage), reported as a diagnostic [6].
- Per-signature silhouette stability and the SigProfiler 0.80/0.20 stability + reconstruction-error rank rule [5][7].
- Cosine-similarity matching of extracted signatures to a caller-supplied reference set [5].
- SigProfilerExtractor `get_normalization_cutoff` with scikit-learn's two-component `GaussianMixture` (k-means++ start, `RandomState`);
  the random state is `SeedSequence(seed).generate_state(1)[0]` as in the reference, for every stream.

**Deviations from the reference tools (declared):**

- The default random stream is .NET `Random`, so replicate draws differ from a SigProfilerExtractor run.
  `stream: RandomStream.NumPyPcg64Dxsm` gives the resampled catalogs, the W and H starts and the clustering start centroids
  that SigProfilerExtractor 1.6.1 draws for the same root seed, rank range and replicate count. The factorisations
  themselves are not bit-identical: the reference runs them in PyTorch, in single precision by default.
- `stabVsRError` has two branches that do not return a valid rank; both are deviations locked by tests
  (`OncologyAnalyzer_SignatureLeftovers_Tests`), found by executing the reference selection block on random
  stability / error tables (3000 tables: 646 of 1643 no-stable-rank tables returned a rank below the candidate range,
  287 of 1357 tables with a stable rank raised IndexError):
  (a) no rank passes the thresholds: the reference prints "We are selecting the lowest possible number of
  signatures" but then walks all ranks and can return a rank below the candidate range (example: ranks 2..4, average
  stability 0.47/0.75/0.74, minimum 0.35/0.68/0.06 gives 1); here the smallest candidate rank (2) is returned;
  (b) the walk finds no significantly worse smaller solution and runs past the first candidate (negative list
  indices wrap, then IndexError; example: ranks 2..4, average 0.54/0.89/0.80, minimum 0.52/0.80/0.73); here the
  smallest candidate (3) is returned.
- Cophenetic correlation of a perfect consensus is 1.0 (Brunet); R `cor` gives NA.
- `ReplicateFit.ConvergenceIterations` counts the iterations until the `tolerance` rule of this library was met. The reference tests the loss every
  `nmf_test_conv` iterations, relative to the first loss and after `min_nmf_iterations`, and reports the zero-based index of the iteration, so the two numbers are not comparable. 0 stands for "ended by the limit" in both.
- Signatures with the same number of mutations keep the order of their clusters; `np.argsort` leaves that order open.
- `SampleFit.Correlation` can differ by 0.001 when the exact correlation lies halfway between two values of 3 decimals: the last bit before the rounding decides then, and SciPy adds in another order
  (1 of 36 814 samples in the comparison with random matrices; exact value −0.1375, −0.138 here and −0.137 there).
- A matrix without mutations and `Log2` with a sample total below 1 are rejected. The reference stops with an `IndexError` for the first and gives negative cells to the NMF for the second.
- A maximum rank above the channel count is rejected; the reference has no such check.
- NNDSVD starts equal those of `Nndsvd.initialize` to rounding error unless V leaves them open: equal products of norms (3 of 2 032 replicate-like matrices of full rank), equal singular values,
  or rank-deficient V (there the reference takes components from rounding noise, here they are 0). For V with zeros a cell that should be 0 can be 1e-17 in the reference, which then does not fill it.
  In the first pair such a cell can have the other sign; the reference then takes the wrong half of the vector and starts with a component of noise. Here the half with the larger sum is taken.
- The correlation with a constant signature is undefined. Its distance to every signature is 1 here; the reference stops with an error (NaN).

The largest exposure of a sample takes up the rounding difference, as in `fit_signatures_pool`. With few mutations spread over many signatures it can become
negative (ten exposures of 0.6: nine times 1 and once −3), in the reference as well.

**Not implemented:**

- Embedded COSMIC reference profiles; **users should rely on:** supplying the COSMIC SBS matrix to
  `MatchToReferenceSignatures` (the library deliberately does not hardcode reference catalogs, matching the
  `FitSignatures` convention).

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Caller chooses Frobenius vs KL/Poisson objective | Assumption | KL matches SigProfiler; Frobenius differs on low counts | accepted | ASM-NMF-02; both are Lee & Seung Theorems 1/2 |
| 2 | Local-optimum / init dependence | Deviation | Output depends on seed | accepted | NMF is non-convex [2]; fixed seed for reproducibility |
| 3 | `MatchToReferenceSignatures` labels each signature with its nearest reference by default (not one-to-one, no cutoff); `oneToOne: true` gives the SigProfilerExtractor Hungarian pairing | Assumption | Two extracted signatures can share a reference unless `oneToOne` | accepted | MutationalPatterns `rename_nmf_signatures` semantics; the cosine is returned for caller cutoffs |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Null matrix / row | `ArgumentNullException` | input contract |
| Empty matrix (0 channels) or 0 samples | `ArgumentException` | a factorisation needs both dimensions |
| Ragged rows | `ArgumentException` | V must be rectangular |
| Negative or non-finite entry | `ArgumentException` | V must be non-negative and finite |
| rank < 1 or rank > channels | `ArgumentException` | k must be a valid inner dimension |
| maxIterations ≤ 0, tolerance < 0 or NaN | `ArgumentException` | iteration/convergence parameters |
| `SelectRank`: sample without mutations | left out; `SampleIndices` names the samples kept | `check_input_samples` |
| `SelectRank`: rank range above the number of samples | lowered to it; `PerRank` lists the ranks evaluated | `startProcess`, `endProcess` |
| `SelectRank`: no sample with mutations | `ArgumentException` | nothing to factorise |
| `SelectRank`: one replicate (only possible when rank 1 is the only one) | standard errors are NaN | `scipy.stats.sem` with `ddof=1` |
| `SelectRank`: a sample of a replicate is constant, not explained at all, or W·H has a zero where the sample has none | correlation or divergence of that sample left out of the mean of `ReplicateFit`; divergence 1000 in the last case | `calculate_similarities`, pandas `mean` |
| `SelectRank`: the reconstruction of a sample has a negative cell, or a zero where the sample has mutations | divergence 1000 (infinite in `scipy.special.rel_entr`) | `calculate_similarities` |
| Exactly factorable V = W₀·H₀ | residual → 0; planted signatures recovered up to perm/scale | INV-NMF-04 [2] |
| `ExtractSignatures`: all-zero V | factors remain near zero; residual 0 | trivially factorable |

### 6.2 Limitations

- Local optimum only (non-convex); a poor seed can yield a worse factorisation.
- Rank selection cost is O(runs × ranks) full NMF fits plus 50 partition restarts per rank; raise `runs` (SigProfilerExtractor: 100) for production-grade stability estimates.
- Reference matching is nearest-reference per signature by default (no cutoff; one-to-one is opt-in) and the reference set must be
  caller-supplied — COSMIC profiles are not embedded.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
// V: 96 channels x N samples of SBS counts.
var result = OncologyAnalyzer.ExtractSignatures(countMatrix, rank: 3);
foreach (var signature in result.Signatures)
{
    // signature is a 96-channel probability distribution (sums to 1).
}
// result.Exposures[j][s] = activity of signature j in sample s.

// Number of signatures unknown: choose it and take the consensus signatures of the replicates.
var selection = OncologyAnalyzer.SelectRank(countMatrix, minRank: 1, maxRank: 10, runs: 100);
var solution = selection.GetSelectedSolution();
// solution.Exposures[j][i] = mutations of signature j in column selection.SampleIndices[i] of countMatrix.

// Explain them by reference signatures (e.g. COSMIC, read with ReadSignatureMatrix) and refit the samples.
var attribution = OncologyAnalyzer.DecomposeAndAssignSignatures(
    countMatrix, OncologyAnalyzer.NameDeNovoSignatures(solution.Signatures), references);
// attribution.Decomposed.Exposures[j][s] = mutations of attribution.Decomposed.Signatures[j] in sample s.
```

From called variants to reference signatures, all steps by channel label:

```csharp
// samples: the variants (contig, 1-based position, reference allele, alternate allele) of each sample.
var catalogs = samples.Select(variants => OncologyAnalyzer.Build96ContextCatalog(variants, referenceSequence).Catalog).ToList();
var cosmic = OncologyAnalyzer.ReadSignatureMatrix(File.ReadLines("COSMIC_v3.4_SBS_GRCh37.txt"));

var selection = OncologyAnalyzer.SelectRank(catalogs, minRank: 1, maxRank: 10, runs: 100);
var deNovo = selection.GetLabelledSignatures();                                             // SBS96A, SBS96B, ...; DBS78A, ID83A with those channels
var nearest = OncologyAnalyzer.MatchToReferenceSignatures(deNovo, cosmic);                   // cosmic[nearest[j].ReferenceIndex].Name
var attribution = OncologyAnalyzer.DecomposeAndAssignSignatures(catalogs, deNovo, cosmic);   // spa_analyze

var fit = OncologyAnalyzer.FitSignatures(catalogs[0], cosmic);                               // fit.Exposures[j] belongs to cosmic[j]
var intervals = OncologyAnalyzer.BootstrapExposures(catalogs[0], cosmic);
```

### 7.2 Applications and Use Cases

- **Discovering novel mutational processes** in a cohort where no reference signature set fits the data well.
- **Cohort decomposition** into a small number of latent signatures plus their per-sample activities.

### 7.3 Related Tests, Evidence, or Documents

- Tests: [OncologyAnalyzer_ExtractSignatures_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_ExtractSignatures_Tests.cs) — Frobenius path, covers `INV-NMF-01`…`INV-NMF-05`
- Tests: [OncologyAnalyzer_NmfRankSelectionReference_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_NmfRankSelectionReference_Tests.cs) — sklearn / scipy / R / SigProfiler locked values
- Tests: [OncologyAnalyzer_SelectRank_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_SelectRank_Tests.cs) — KL objective, rank selection, cosine matching; covers `INV-NMF-03`, `INV-NMF-06`, `INV-NMF-07`
- Tests: [OncologyAnalyzer_SigProfilerSolutions_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_SigProfilerSolutions_Tests.cs) — solutions of every rank against the executed `sigProfilerExtractor()`
- Tests: [OncologyAnalyzer_NmfInitialization_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_NmfInitialization_Tests.cs) — start values against the executed `_initialise_wh`
- Tests: [OncologyAnalyzer_SignatureDecomposition_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_SignatureDecomposition_Tests.cs) — decomposition and refit against the executed `spa_analyze()`
- Tests: [OncologyAnalyzer_SignatureChainOracle_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_SignatureChainOracle_Tests.cs) — extraction, rank choice and matching inside the chain that starts at called variants
- Evidence: [ONCO-SIG-002-Evidence.md](../../../docs/Evidence/ONCO-SIG-002-Evidence.md)
- Related algorithms: [Mutational_Signature_Fitting](Mutational_Signature_Fitting.md), [Mutational_Signature_Exposure_Bootstrap](Mutational_Signature_Exposure_Bootstrap.md), [SBS96_Trinucleotide_Context_Catalog](SBS96_Trinucleotide_Context_Catalog.md)

## 8. References

1. Lee D.D., Seung H.S. (2001). Algorithms for Non-negative Matrix Factorization. Advances in Neural Information Processing Systems 13 (NIPS 2000). https://papers.nips.cc/paper/1861-algorithms-for-non-negative-matrix-factorization
2. Non-negative matrix factorization. Wikipedia. https://en.wikipedia.org/wiki/Non-negative_matrix_factorization
3. Alexandrov L.B., Nik-Zainal S., Wedge D.C., Campbell P.J., Stratton M.R. (2013). Deciphering Signatures of Mutational Processes Operative in Human Cancer. Cell Reports 3(1):246–259. https://doi.org/10.1016/j.celrep.2012.12.008
4. Alexandrov L.B. et al. (2020). The repertoire of mutational signatures in human cancer. Nature 578:94–101. https://doi.org/10.1038/s41586-020-1943-3 ; COSMIC SBS96: https://cancer.sanger.ac.uk/signatures/sbs/sbs96/
5. Islam S.M.A., Díaz-Gay M., Wu Y., et al. (2022). Uncovering novel mutational signatures by de novo extraction with SigProfilerExtractor. Cell Genomics 2(11):100179. https://doi.org/10.1016/j.xgen.2022.100179 ; https://github.com/AlexandrovLab/SigProfilerExtractor
6. Brunet J-P., Tamayo P., Golub T.R., Mesirov J.P. (2004). Metagenes and molecular pattern discovery using matrix factorization. PNAS 101(12):4164–4169. https://doi.org/10.1073/pnas.0308531101
7. Rousseeuw P.J. (1987). Silhouettes: a graphical aid to the interpretation and validation of cluster analysis. J. Comput. Appl. Math. 20:53–65. https://doi.org/10.1016/0377-0427(87)90125-7
8. Crouse D.F. (2016). On implementing 2D rectangular assignment algorithms. IEEE Transactions on Aerospace and Electronic Systems 52(4):1679–1696. https://doi.org/10.1109/TAES.2016.140952 ; SciPy `scipy/optimize/rectangular_lsap/rectangular_lsap.cpp`, v1.18.1
9. Boutsidis C., Gallopoulos E. (2008). SVD based initialization: A head start for nonnegative matrix factorization. Pattern Recognition 41(4):1350–1362. https://doi.org/10.1016/j.patcog.2007.09.010
