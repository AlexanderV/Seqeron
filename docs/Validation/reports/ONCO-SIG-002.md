# Validation Report: ONCO-SIG-002 — De-novo Mutational Signature Extraction via NMF (+ rank selection + COSMIC matching)

- **Validated:** 2026-06-24   **Area:** Oncology
- **Canonical method(s):**
  `OncologyAnalyzer.ExtractSignatures(countMatrix, rank, [NmfObjective], maxIterations, tolerance, seed)`,
  `OncologyAnalyzer.SelectRank(countMatrix, minRank, maxRank, …)`,
  `OncologyAnalyzer.MatchToReferenceSignatures(extracted, references)`,
  records `SignatureExtractionResult`, `RankStability`, `RankSelectionResult`, `SignatureMatch`, enum `NmfObjective`.
  (NNLS refitting `FitSignatures`/`CosineSimilarity`/`ReconstructCatalog` already validated CLEAN 2026-06-16; this
  session re-validates the de-novo NMF additions from commits `2bcfb0ff` + `2a0e3ac7`.)
- **Stage A verdict:** PASS
- **Stage B verdict:** PASS

This session targets the de-novo extraction layer added by the limitations campaign:
- `2bcfb0ff` — `ExtractSignatures` (Lee & Seung 2001 Frobenius multiplicative updates; L1-normalised signatures).
- `2a0e3ac7` — KL/Poisson objective (Theorem 2) overload, automatic `SelectRank` (Brunet 2004 cophenetic +
  SigProfiler silhouette stability + reconstruction error), and `MatchToReferenceSignatures` (cosine vs COSMIC).

## Stage A — Description

### Sources opened & what they confirm (retrieved this session)

| Source | URL | What it confirmed |
|--------|-----|-------------------|
| Non-negative matrix factorization (Wikipedia, cites Lee & Seung) | https://en.wikipedia.org/wiki/Non-negative_matrix_factorization | Frobenius MU rules `H ← H ⊙ (WᵀV) ⊘ (WᵀWH)`, `W ← W ⊙ (VHᵀ) ⊘ (WHHᵀ)`; squared-Euclidean and a KL-divergence objective are the two Lee & Seung variants; iterate to convergence. |
| NMF::cophcor (CRAN, cites Brunet 2004) | https://search.r-project.org/CRAN/refmans/NMF/html/cophcor.html | Cophenetic correlation = Pearson correlation between consensus-induced sample distances and the cophenetic distances of a hierarchical clustering (default **average** linkage); consensus treated as a similarity ⇒ distance; value 1 = perfectly stable clustering. |
| Lee & Seung (2001) Theorems 1 & 2 (Evidence doc §, proof guide arXiv:2501.11341) | per Evidence | Frobenius (Thm 1) and KL (Thm 2) update rules verbatim; both objectives monotonically non-increasing; KL `D(V‖WH)=Σ(V·log(V/WH)−V+WH)`. |
| Brunet 2004 / SigProfiler (Islam 2022) / Alexandrov 2013 (Evidence doc) | per Evidence | Consensus = mean connectivity (sample→argmax metagene); cophenetic rank rule; stability = per-signature silhouette (Rousseeuw 1987 `s=(b−a)/max(a,b)`); accept if avg ≥ 0.80, min ≥ 0.20; de-novo→reference matched by cosine. |

### Formula check (vs source, vs code)

- **Frobenius MU (Theorem 1):** `UpdateH`/`UpdateW` (OncologyAnalyzer.cs:3680, 3711) implement
  `H ← H ⊙ (WᵀV) ⊘ (WᵀWH)` and `W ← W ⊙ (VHᵀ) ⊘ (WHHᵀ)` exactly, with the denominator floored by ε=1e-12 to
  avoid 0/0. Matches Lee & Seung / Wikipedia verbatim. ✅
- **KL/Poisson MU (Theorem 2):** `UpdateHKl`/`UpdateWKl` (3744, 3782) implement
  `H_aμ ← H_aμ·(Σ_i W_ia V_iμ/(WH)_iμ)/(Σ_i W_ia)` and `W_ia ← W_ia·(Σ_μ H_aμ V_iμ/(WH)_iμ)/(Σ_μ H_aμ)` exactly;
  (WH) floored to avoid V/0, column/row sums floored. Matches Theorem 2 verbatim. ✅
- **KL objective** `KullbackLeiblerDivergence` (3820): `Σ(V log(V/WH) − V + WH)` with the `V=0 ⇒ V log V→0` limit
  (adds only `+WH`). Matches the generalized-KL definition. ✅
- **L1 column normalization** `NormalizeSignatureColumns` (3910): each signature column of W divided by its sum,
  scale absorbed into the matching H row so W·H is invariant (COSMIC: each signature is a probability
  distribution over the 96 channels). ✅
- **Consensus / cophenetic** (`AssignSamplesToClusters` 4206 = argmax metagene; `CopheneticCorrelation` 4234 on
  distance `1−consensus`; `AverageLinkageCopheneticDistances` 4293 UPGMA): matches Brunet 2004 / the CRAN/nimfa
  definition; all-ones consensus ⇒ zero-variance distance ⇒ returns 1.0 (Brunet "perfect consensus = 1"). ✅
- **Silhouette stability** `SignatureStability` (4392): clusters the runs×k signatures by greedy one-to-one cosine
  match to run-0, per-point silhouette `(b−a)/max(a,b)` with cosine distance; single-cluster ⇒ s=0 (Rousseeuw
  convention). Average and minimum over signatures. Matches Rousseeuw 1987 + SigProfiler "silhouette of the
  cluster corresponding to that signature." ✅
- **Selection rule** `ChooseRank` (4540): largest k with avg ≥ 0.80 and min ≥ 0.20 (SigProfiler defaults), else
  highest-average-stability (ties → smallest/most-parsimonious). ✅
- **Cosine matching** `MatchToReferenceSignatures` (4609): each extracted signature labelled with the reference of
  maximal cosine — the per-signature reduction of SigProfiler's Hungarian "maximise total cosine." ✅

### Edge-case semantics check

- Rank 1 / <2 samples ⇒ cophenetic = 1.0 (every consensus entry 1, all-ones; Brunet trivial case). ✅
- KL with V=0 entries ⇒ log term vanishes, +(WH) retained; (WH) floored to avoid log(·/0). ✅
- NMF non-convexity ⇒ planted-truth recovery only guaranteed up to permutation/positive scaling on separable
  (pure-channel) factorable data; tests use seeded init + separable W₀,H₀ and run to tight convergence. ✅
- Single run ⇒ no cross-run dispersion ⇒ stability treated as 1.0 (documented). ✅
- Validation: null/empty/ragged/negative/NaN matrix, rank<1 / rank>channels / maxIter≤0 / tol<0, minRank<1 /
  maxRank<minRank / maxRank>channels / runs<1 / threshold∉[0,1], reference null/empty/mismatch — all throw
  `ArgumentNullException` / `ArgumentException`. ✅

### Independent cross-check (numbers — recomputed this session, NOT from repo code)

Independent NumPy reimplementations of the Lee & Seung updates on planted V = W₀·H₀ (separable):

| Check | Independent result | Spec/code expectation |
|-------|--------------------|-----------------------|
| Frobenius residual ‖V−WH‖²_F, exact rank-2 V (W₀=[[5,0],[0,4],[2,1],[1,3]], H₀=[[6,0,3,2],[0,5,1,4]]) | 4.07e-9 | < 1e-6 (M1) ✅ |
| Frobenius objective monotone non-increasing over 200k iters | no violation | INV-NMF-3 ✅ |
| L1-normalised extracted signature column sums | [1.0, 1.0] | sum = 1 (M5) ✅ |
| Planted sig 0 / sig 1 best cosine to extracted | 1.000000 / 1.000000 | ≈1 perm/scale (M3) ✅ |
| KL divergence D(V‖WH) on factorable V | 0.0, monotone (no violation) | INV-KL-1 ✅ |
| KL planted recovery cosine (sig 0 / sig 1) | 0.999237 / 0.995802 | > 0.99 (M-KL2) ✅ |
| cos(5·refA, refA) / cos(5·refA, refB), refA=[.7,.1,.1,.1] | 1.0 / 0.3077 | 1.0 / <0.5 (M-MT1) ✅ |

### Findings / divergences

None material. Documented, sourced assumptions: KL is a caller-selectable objective (Frobenius default preserved
byte-for-byte via overload routing); consensus = argmax-metagene + average-linkage cophenetic (Brunet via
nimfa/NMF-CRAN, PNAS full text gated); stability = average silhouette with cosine distance (SigProfiler /
Rousseeuw); matching = greedy best-cosine per extracted signature. The TestSpec note that Brunet's "first rank
where cophenetic falls" is reported but the *selection* uses the SigProfiler stability threshold is correct and
intentional — cophenetic is exposed in `RankStability` for auditability while `ChooseRank` follows Islam 2022.
Stage A: **PASS**.

## Stage B — Implementation

### Code path reviewed (file:line)

`src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.cs`:
- `ExtractSignatures` overloads (3431 Frobenius-default → 3485 objective-explicit); `RunNmf` core loop (3537);
  `ValidateCountMatrix` (3602); `ValidateRankAndStop` (3508); `InitializeNonNegativeFactor` (3659).
- Frobenius `UpdateH`/`UpdateW` (3680/3711); KL `UpdateHKl`/`UpdateWKl` (3744/3782);
  `KullbackLeiblerDivergence` (3820); `FrobeniusResidualSquared` (3884); `MultiplyWh` (3857);
  `NormalizeSignatureColumns` (3910); `TransposeColumnsToSignatures` (3942); `RowsToReadOnly` (3962).
- `SelectRank` (4062) + `DerivedSeed` (4191), `AssignSamplesToClusters` (4206), `CopheneticCorrelation` (4234),
  `AverageLinkageCopheneticDistances` (4293), `SignatureStability` (4392), `ChooseRank` (4540).
- `MatchToReferenceSignatures` (4609) reusing `CosineSimilarity` + `ValidateSignatures`.

### Formula realised correctly? (evidence)

Yes. Every update/objective formula is the cited expression verbatim (see Stage A formula table). The relative-
improvement stop (3575) relies on the proven monotone non-increase (Thm 1/2) and so cannot loop forever; the L1
normalization runs once after convergence and is W·H-invariant. `SelectRank` reuses `RunNmf` per (rank, run) with
a deterministic derived seed, builds the Brunet consensus, computes cophenetic + silhouette stability + mean
error, and selects via the SigProfiler rule. The independent NumPy reruns above reproduce the same residuals,
monotonicity, recovery cosines, and matching values that the actual code produces (all 40 tests pass).

### Cross-verification table recomputed vs code

The Stage-A independent numbers were all reproduced by the actual code through the passing test classes:
`OncologyAnalyzer_ExtractSignatures_Tests` (19: exact reconstruction < 1e-6, product recovers V, planted recovery
cosine, nonnegativity, L1 sum=1, monotonicity, SBS-96, determinism, 10 guards) and
`OncologyAnalyzer_SelectRank_Tests` (21: KL monotonicity + planted recovery > 0.999, KL L1 + determinism,
Frobenius backward-compat, SelectRank picks k0=2, rank-1 cophenetic = 1.0, error vs rank, cosine matching
1.0/cross<0.5, validation guards). Filtered run: **40 passed, 0 failed**.

### Variant/delegate consistency

The Frobenius-default `ExtractSignatures` overload routes to the objective-explicit overload with
`NmfObjective.Frobenius` (3437), so the original behaviour is preserved exactly (test M-KL5 asserts equal
FinalResidual). `SelectRank` and `SignatureStability` reuse `RunNmf` and `CosineSimilarity` — no divergent
re-implementation. `MatchToReferenceSignatures` reuses the validated `CosineSimilarity`.

### Numerical robustness

All denominators floored by ε=1e-12 (MU divisors, (WH) in KL, cophenetic variance, silhouette denom); the
relative-improvement stop guards against infinite loops and is backed by the monotonicity theorem; `Math.Log`
only on a floored positive ratio; nonnegativity preserved by the multiplicative structure (init drawn from
(0,1]+ε so no factor entry starts at 0). No overflow concern on count-scale inputs.

### Test quality audit (HARD gate)

- **Sourced, not code-echoes:** expectations are planted ground truth and paper formulas — residual < 1e-6
  (Lee & Seung fixed point), recovery cosine ≈ 1 (separability), L1 sum = 1 (COSMIC), monotone objective
  (Thm 1/2), cophenetic = 1 at rank 1 (Brunet), cos(5·ref,ref)=1 (scale invariance). All independently
  reproduced here via NumPy, not read off the implementation. A wrong update rule would break the residual /
  recovery / monotonicity assertions; a wrong matcher would break M-MT1/M-MT2.
- **Deterministic:** seeded init + derived per-(rank,run) seeds; determinism tests assert byte-identical repeats.
- **Coverage:** all M/S/V rows of TestSpec Appendices A & B implemented; 10 + 1x validation-guard set.
- **Honest green:** FULL unfiltered `Seqeron.Genomics.Tests` = **18213 passed, 0 failed, 0 skipped** (1 benchmark
  marked Skipped by design); `dotnet build` 0 warnings / 0 errors.

**Gate result: PASS.**

### Findings / defects

No code defect. No code change was required this session.

## Verdict & follow-ups

- **Stage A: PASS.** Frobenius (Thm 1) and KL/Poisson (Thm 2) multiplicative updates, the KL divergence, L1
  signature normalization, Brunet consensus/cophenetic (average linkage on 1−consensus), Rousseeuw silhouette
  stability with the SigProfiler 0.80/0.20 rule, and cosine reference matching all match Lee & Seung 2001,
  Brunet 2004, Alexandrov 2013/2020 (COSMIC), Islam 2022 and Rousseeuw 1987 verbatim. Assumptions are declared
  and standard.
- **Stage B: PASS.** Code realises every validated formula; independent NumPy cross-checks (Frobenius residual
  4e-9, KL divergence → 0, planted recovery cosine 1.0 / 0.999, cos(5·refA,refA)=1.0 vs cross 0.31) match the
  actual code via 40 passing unit tests; numerically robust; tests assert exact sourced values, not tautologies.
- **End-state: ✅ CLEAN.** No defect; the de-novo NMF extraction, automatic rank selection, and COSMIC cosine
  matching are fully functional. Full suite green (18213/0).

## Re-review B23 (2026-12-23) — supersedes the 2026-06 verdicts

Finding numbers refer to `docs/Validation/review-2026-09/B23.md`.

- Stage A: ❌ → fixed. `SelectRank` was described as the SigProfilerExtractor stability procedure but was a different one (F4); the cophenetic coefficient is a diagnostic only (F7); the greedy deconstructSigs fit was documented as "intentionally simplified" although its source is obtainable (F41).
- Stage B: ❌ → fixed.
  - **Fit (F1, F2):** the NNLS solver used an absolute tolerance and normal equations (did not terminate on a catalog scaled by 1e6, wrong support when scaled by 1e-12). Now a port of the Lawson–Hanson reference; `scipy.optimize.nnls` on 500 random COSMIC refits: ≤ 8.0e-15 relative. Non-finite input is rejected.
  - **NMF updates (F3):** no defect; equal to scikit-learn `solver="mu"` from identical initial factors (≤ 1.8e-15 relative).
  - **Rank selection (F4–F6, F9):** port of SigProfilerExtractor 1.6.1; UPGMA tie order from R `hclust`.
  - **Matching (F8, F38):** nearest reference by default; optional one-to-one assignment (`oneToOne`) as `subroutines.py::evaluation`.
  - **Added:** `FitSignaturesGreedy` (F41, 249 fits executed in R, 1e-9) and trinucleotide normalisation (F40, 1e-15).
- COSMIC reference signatures are not bundled: the COSMIC terms require a licence for commercial use (checked 2026-12-23, https://cancer.sanger.ac.uk/cosmic/license). The caller supplies them.

## Round 2 of the B23 review (2026-12-25) — WP21 and WP24

- `SelectRank` returns the solution of every rank: consensus signatures, whole-number exposures of the original
  samples, the stability of every signature and the per-sample L2 errors (`RankSolution`, `SampleIndices`,
  `GetSelectedSolution()`; F103). Samples without mutations are left out and both rank limits are lowered to the
  number of samples left (F104); cluster silhouettes are rounded to 3 decimals before mean and minimum, as
  `subroutines.py` does (F105); an explicit `matrix_normalization` cutoff can be passed (`manualCutoff`, F106); a
  NaN tolerance and an iteration limit of `int.MaxValue` no longer break the extraction (F107);
  `RelativeFrobeniusError` is the reference's `Matrix Frobenius%` while `MeanReconstructionError` keeps its own
  meaning, the mean replicate objective (F108); the rank-sum p-value calls `StatisticsHelper.TwoSidedNormalPValue`
  (F109).
- Oracle: the unmodified `sigProfilerExtractor()` 1.6.1 from its input check to `stabVsRError` on 900 random cases
  (1 735 ranks): 0 differences in the samples kept, the ranks evaluated, 27 371 exposures, the stabilities, 9 911
  L2 errors, the Frobenius errors and the p-values; signatures within 2.3e-16 (48 cases stored,
  `OncologyAnalyzer_SigProfilerSolutions_Tests`).
- **Deviation list, current (each one documented in `Mutational_Signature_Extraction_NMF.md` §5.3; 1, 2, 3, 5, 6 and 7
  are locked by a test, 4 — the order of equal totals — is not):**
  1. The default random stream is .NET `Random`; `RandomStream.NumPyPcg64Dxsm` reproduces the draws of
     SigProfilerExtractor for a root seed. The factorisations themselves are not bit-identical, because the
     reference runs them in PyTorch (single precision by default), so every test that compares solutions gives
     both sides the same factors.
  2. `ChooseRank` never returns a rank outside the candidate range: where the reference walks past its list it
     returns the smallest candidate (no stable rank), or raises `IndexError` (F39).
  3. The cophenetic correlation of a perfect consensus is 1.0 (Brunet); R `cor` gives NA (F6).
  4. Signatures with the same number of mutations keep the order of their clusters; `np.argsort` leaves it open.
  5. Rejected input the reference accepts or fails on differently: a matrix without any mutation, `Log2` with a
     sample total below 1, and a maximum rank above the channel count.
  6. Defaults that are library choices, not the reference's: 20 NMF replicates (SigProfilerExtractor: 100) and the
     Frobenius objective of `ExtractSignatures` (`SelectRank` uses KL, as SigProfiler does).
  7. Reproduced, not deviating: the largest exposure of a sample takes up the rounding difference and can become
     negative with few mutations on many signatures, as in `fit_signatures_pool` (F110).
- WP27 added what the document had listed as not implemented: the standard errors of signatures and activities, the
  fit of every replicate (`*_NMF_Convergence_Information.txt`), and `exome` and `allowStabilityDrop` of the rank
  choice. Oracle: the same program on 1 200 further cases (2 081 ranks, 232 of them with 8 or more signatures):
  0 differences in the rank choices of the four settings, standard errors and replicate fits within 1e-15, the matrix
  given to the NMF equal to the last bit (57 cases stored). The number of iterations of a replicate is that of this
  library's stopping rule and is not comparable with the reference's.
- WP31 added the fit of every sample by the solution of a rank (`RankSolution.SampleFits`, `*_Samples_stats.txt`) and its
  summary per rank (`RankStability.SampleFits`, the columns behind the stabilities in `All_solutions_stat.csv`). Oracle:
  the same program on 1 050 cases (1 774 ranks): 86 592 values of samples and 17 740 of ranks equal to the last bit; the two
  functions alone on 3 000 random pairs of matrices: 1 of 294 512 values differs, a correlation of exactly −0.1375 that
  SciPy rounds the other way. A negative cell of a reconstruction makes the divergence infinite (1000), as in SciPy; before
  it was undefined.
  16 mutants of the statistics, their roundings and summaries and of the cosine limits all fail a test (2026-12-26).
- WP32 added the step after the extraction: `DecomposeAndAssignSignatures` refits the samples to the de-novo signatures, decomposes these into
  the caller's reference signatures and refits the samples to the signatures found, with the penalties and the label rules of
  SigProfilerAssignment 1.1.6 (`spa_analyze`). Oracle: the unmodified function on 3 000 random cases: the same signatures and the same novel ones in
  9 158 decompositions (shares differ by at most 0.02 points in 8), activities equal in 17 912 refitted samples except for 3 samples with one
  mutation elsewhere and 22 with a novel signature called SBS1 or SBS5 (44 cases stored). `SelectRank` and `ExtractSignatures` have the NNDSVD
  starts of `nmf_init` (3 000 matrices; equal unless rounding noise decides in the reference) and `SelectRank` the distance
  `clustering_distance="correlation"` (120 cases, 239 ranks, no difference). Documented deviations: `Mutational_Signature_Fitting.md` §5.3 and
  `Mutational_Signature_Extraction_NMF.md` §5.3.
  26 of 29 mutants fail a test (2026-12-26). The 3 others give the same results on all 3 000 cases: two change what happens when a fit gets better by
  rounding noise after a signature was removed, one the sign rule of the first singular pair.
- WP33 added overloads that take catalogs and signatures with channel labels for the fits, the extraction, the rank selection, the matching and the assignment (F176). The chain test uses them and compares the fits of the samples too
  (`SampleFits`, key `fits` of the 12 stored cases, written by the same run of `sigProfilerExtractor()`).
- WP34 extended the step to the other classes and to `cosmic_fit`. Two defects: `GetLabelledSignatures()` and `NameDeNovoSignatures` called signatures with 78, 83, 48 or 32 channels `SBS96A` (F180), and `AssignSignatures`
  ignored `ExcludedSignatures` (F181). Added: the probabilities per channel and per mutation (F182), SBS-1536 and SBS-288 with collapsing to SBS-96 (F183), labelled overloads of `AssignSignatures` and `DecomposeSignatures`, and
  the subgroups as `SignatureSubgroups` (F184). Oracle: `spa_analyze()` on 700 random cases of ten combinations of class and collapsing, each with the chain after the extraction and with `cosmic_fit`: the same names, signatures,
  novel signatures and activities in 1 452 decompositions and 4 218 refitted samples, probabilities within 6e-15 (45 cases stored). `SelectRank` with 1 536 channels: 8 cases, 12 ranks, no difference.
  All 22 mutants of this package fail a test (2026-12-26); for one of them, the channel labels of the decomposition in the chain, an assertion was added.
- The cophenetic correlation agrees with R `hclust` on 4 678 matrices, 4 641 of them with equal distances (1.4e-14). The
  average linkage of the Infrastructure library gives another value for 1 099 of them, up to 0.095, and is not used here.
- Equal costs in the assignment (clustering of the replicates, `oneToOne` matching) are resolved as in SciPy 1.18.1:
  40 000 random matrices, 0 other assignments; the former solver differed in 6 989 of them, always at equal cost.
- **Chain test (A2-40 c, F125):** `OncologyAnalyzer_SignatureChainOracle_Tests` runs variants → SBS96 catalog →
  trinucleotide normalisation → extraction and rank choice → reference matching → NNLS and sum-constrained refit →
  bootstrap interval → presence rule on 12 stored cases (4 508 variants, 48 sample catalogs, 36 ranks) against
  SigProfilerMatrixGenerator 1.6.0, deconstructSigs 1.9.0, SigProfilerExtractor 1.6.1, scipy, sigminer 2.4.1 and MSA,
  executed in that order on the same input (`TestData/Oncology/signature_chain_oracle.py`,
  `signature_chain_oracle.R`). What is chained in the test: the catalog of step 1 is the input of steps 2, 3, 5 and 6,
  the signatures of step 3 are the input of step 4 and the exposures of step 5 are the input of step 7. What is not
  chained: the refit and the bootstrap use the five fixed COSMIC references, not the matched ones, so that they do
  not depend on the labelling; the normalised catalog of step 2 is compared but not fitted (the reference pipelines
  fit the raw counts); the NMF factors come from the stand-in of `sigprofiler_selectrank_oracle.py` (deviation 1),
  and the argmax of step 4 and the 0.06 cut-off of step 7 are in the generator, taken from `cos_sim` and
  `whichSignatures.R` but not executed from them.
- 18 of 23 mutants of the steps of the chain fail the chain test: the direction of the exome-to-genome factor and the
  missing division by the total, the two roundings of `L2_Norm_%`, the exposure rounding and the sample that takes the
  rounding difference, the silhouette rounding, the signature order, the presence cut-off, the burden in the
  sum-constrained matrix, the position limit, the duplicate rule and the channel order of the catalog, the purine
  folding of the context, the squares in the cosine, the one-sided percentile interval, the replicate mean and the
  variance of the rank-sum statistic (that last one only after the p-value column was added to the test, which the
  mutant found missing). The 4 survivors are branches the 12 stored cases do not reach: which of two equal cosines
  wins (deviation 4), a catalog total below 1, a fit that is all zero, and the 2-decimal rounding of the stabilities
  in the rank choice (locked by the 900-case oracle of this report instead). One mutant did not compile.
- **Stage A: PASS. Stage B: PASS** (after the fixes of F1–F9, F38–F41, F103–F110; evidence: the oracle tests of this
  section and the chain test, 719 oncology signature tests green on 2026-12-25).
