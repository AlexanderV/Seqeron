# Test Specification: ONCO-NEOFITNESS-001

**Test Unit ID:** ONCO-NEOFITNESS-001
**Area:** Oncology (neoantigen immune fitness; gap-analysis items 50 and 53)
**Algorithm:** Neoantigen fitness model of Luksza et al. 2017: recognition potential A x R, clone fitness F = -max(A x R) over the clone's inherited neoantigens, relative effective population size n(tau) = sum X exp(F tau), generalised aggregation (eq. 6), sum and load models, homogeneous model, average fitness, predicted clone frequencies and dominant clone, tree averaging
**Status:** ☐ In Progress (U3 TestSpec; no code yet)
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

Research-grade, alpha, not for clinical or diagnostic use.

---

## 1. Evidence Summary

Evidence file: `docs/Evidence/ONCO-NEOFITNESS-001-Evidence.md` (S1-S6, H1-H8, C1-C9, A1-A4 refer to it). Oracle: the AUTHORS' ORIGINAL 2017 code (Supplementary Data 7, python 2 -> 3 shim, blastp 2.12.0+) for A, R, exclusion weight and recognition potential of synthetic neoantigens; the paper's equations (plain python) for the clone / tumour level; script `tools/review/oracles/B31/neo_fitness_oracle.py`, corpus `TestData/NeoantigenFitness/luksza2017_fitness_oracle.jsonl.gz` (231 rows: 1 meta, 154 epitope, 66 neoantigen, 10 tumor; tumour neoantigens are given as amplitude, R and exclusion flag, so the C# test builds `FitnessNeoantigen` records from them directly). The shim reproduces the authors' shipped Output on 1870 real neoantigens to 4.8e-12; the clone-fitness rule (F = -max potential) holds on all 774 clones of the published Supplementary Data 4 with difference 0.0.

Dependency: ONCO-IMMUNOGEN-001 (same batch) owns A (`MhcAmplitude`), R (`RecognitionProbability` / `Foreignness`), `BestUngappedAlignment` and `IsAnchorExcluded`; this unit does not redefine or retest them (its core API takes A, R and the exclusion flag as numbers). Only the convenience overload `ScoreNeoantigen` calls them, so that overload (S8 / C2) is the one item that waits for IMMUNOGEN's code; its final type name is taken from IMMUNOGEN's TestSpec.

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Luksza et al. 2017, Nature 551:517 (author manuscript, Methods eqs. 1-19) | 1 | https://doi.org/10.1038/nature24473 ; https://pmc.ncbi.nlm.nih.gov/articles/PMC6137806/ | 2026-12-23 |
| 2 | Luksza 2017 Supplementary Information + Reporting Summary | 1 | https://static-content.springer.com/esm/art%3A10.1038%2Fnature24473/MediaObjects/41586_2017_BFnature24473_MOESM2_ESM.pdf | 2026-12-23 |
| 3 | Luksza 2017 Supplementary Data 7, original code + data (oracle) | 3 | `..._MOESM9_ESM.zip` (sha256 49c7ec84...) | 2026-12-23 |
| 4 | Luksza 2017 Supplementary Data 4, published A, R, recognition potential, clone fitness (truth set, 774 clones) | 1 | `..._MOESM6_ESM.xlsx` (sha256 b54263be...) | 2026-12-23 |
| 5 | Luksza 2017 Supplementary Data 5 / `iedb.fasta` (IEDB epitope records, CC BY 4.0) + IEDB licence statement | 1 / 2 | `..._MOESM7_ESM.zip` ; https://discuss.iedb.org/t/iedb-coretrustseal-approved-application/205 | 2026-12-23 |
| 6 | LukszaLab/NeoantigenEditing (2022 model): read, NOT used (ACRRI terms of use) | 3 | https://github.com/LukszaLab/NeoantigenEditing | 2026-12-23 |

### 1.2 Key Evidence Points

1. n(tau) = N(tau) / N(0) = sum_alpha X_alpha exp(F_alpha tau) (sum X = 1) - eqs. (1), (3), (4), S1.1-S1.2.
2. F_alpha = -max_{i in Clone alpha}(A_i x R_i); recognition potential = A x R; neoantigens with a non-hydrophobic wild-type residue at position 2 or 9 are excluded (contribute 0) - eq. (2), S1.3, S1.6, S1.10, S3.3.
3. A clone inherits the neoantigens of all its ancestors; subclones have the same or lower fitness than their ancestors - S1.4, S4.3.
4. eq. (6): F(beta) = sum_i [exp(-beta f_i) / Z(beta)] f_i, f_i = -A_i R_i; beta -> infinity = max model; beta = 0 = mean (printed weights) - S1.5, C2. eq. (16) sum, eq. (17) load, eq. (18) n = exp(F tau), eq. (19) <F> = sum X F - S1.12.
5. tau = 0.09 (amplitudes above 11.1 are suppressed: 1/0.09), a = 26, k = 4.87 (code 4.86936), eps/[L] = 0.0003, neoantigen mutant affinity < 500 nM - S1.7-S1.9, S3.1.
6. Five best trees are averaged with weights proportional to their likelihood - S1.11.
7. Published clone fitness = -max(recognition potential) of the clone's rows, difference 0.0 on all 774 clones - S4.1.
8. Hand values H4 (e^-1), H5 (0.6207276647028654), H7 (aggregations) - Evidence.

### 1.3 Documented Corner Cases

C1 BLAST vs gapless R (owner: IMMUNOGEN; corpus flag `original_complete`); C2 eq. (6) at beta = 0 is the mean while eq. (16) is the sum; C3 clone without neoantigens (A1); C4 residue-class label typo not reproduced; C5 frequencies need not sum to 1 (ratio form); C6 mutant Kd <= 0; C7 exp underflow / softmax shift; C8 non-nonamer; C9 cohort-level model only (Evidence "Documented Corner Cases").

### 1.4 Known Failure Modes / Pitfalls

1. Treating n(tau) as an absolute decision value for one patient (it ranks tumours inside a cohort; retrospective, 3 cohorts) - S1.13, C9.
2. Computing the clone fitness from the clone's own neoantigens only (ignoring ancestors) - S1.4, S4.3.
3. Using the sum model or the mean for beta = 0 interchangeably - C2.
4. Dropping clones without neoantigens from the frequency sum (n would then exceed the true value) - C5, S4.4.
5. Reading R from BLAST output (misses hits) instead of the exhaustive gapless score - C1.

---

## 2. Canonical Methods Under Test

New public static class `NeoantigenFitnessModel` in namespace `Seqeron.Genomics.Oncology`, new file `src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/NeoantigenFitness.cs` (the README B31 row lists `NeoantigenImmunogenicity.cs` for the immunogenicity units and no file for this one; the type is self-contained, so the lead may merge it into that file without an API change). Every XML summary states "Research-grade, alpha, not for clinical or diagnostic use." and cites: Luksza et al. 2017 Nature 551:517 (doi:10.1038/nature24473), Methods eqs. (1)-(19), and the authors' Supplementary Data 7 code.

```csharp
public static class NeoantigenFitnessModel
{
    public const double AlignmentMidpoint = 26.0;      // a (eq. 9; code run.sh)
    public const double AlignmentSteepness = 4.86936;  // k (code; paper text rounds to 4.87)
    public const double TimeScale = 0.09;              // tau (Methods "Model parameters")
    public const double WildTypePseudocount = 0.0003;  // eps/[L] (eq. 8)
    public const double MaxMutantKdNm = 500.0;         // neoantigen = mutant nonamer with predicted affinity < 500 nM

    /// How the neoantigens of one clone are aggregated into F (Methods eqs. 2/5, 6, 16, 17).
    public enum NeoantigenAggregation
    {
        MaxRecognitionPotential = 0,   // F = -max(A R)                 eq. (2), (5)
        SoftWeighted = 1,              // F = sum_i exp(-b f_i)/Z f_i    eq. (6), f_i = -A_i R_i, beta >= 0
        SumRecognitionPotential = 2,   // F = -sum(A R)                 eq. (16)
        NeoantigenLoad = 3             // F = -count                    eq. (17)
    }

    /// One neoantigen as the fitness model sees it: amplitude A, recognition probability R in [0,1], exclusion flag
    /// (non-hydrophobic wild-type residue at position 2 or 9). A and R are computed by ONCO-IMMUNOGEN-001.
    public readonly record struct FitnessNeoantigen(string Id, double Amplitude, double RecognitionProbability, bool IsAnchorExcluded = false)
    {
        /// A x R, or 0 when excluded.
        public double RecognitionPotential { get; }
    }

    /// One clone of the tumour tree. Frequency = exclusive clone frequency X_alpha (N_alpha(0)/N(0)); Neoantigens = those
    /// ACQUIRED in this clone (ancestors' are inherited by the model); ParentId null = root.
    public readonly record struct FitnessClone(int Id, int? ParentId, double Frequency, IReadOnlyList<FitnessNeoantigen> Neoantigens);

    /// Per-clone result. NeoantigenCount = own + inherited; InclusiveFrequency = X + all descendants;
    /// PredictedFrequency = X exp(F tau) / sum; DominantNeoantigenId = id of the max-potential neoantigen (null when none or
    /// not the max model).
    public readonly record struct CloneFitness(int CloneId, int? ParentId, double Frequency, double InclusiveFrequency,
        int NeoantigenCount, string? DominantNeoantigenId, double Fitness, double PredictedFrequency);

    public readonly record struct TumorFitness(double Tau, NeoantigenAggregation Aggregation, double Beta,
        double RelativePopulationSize, double AverageFitness, int DominantCloneId, IReadOnlyList<CloneFitness> Clones);

    /// A x R, or exactly 0 when isAnchorExcluded. amplitude >= 0, probability in [0,1], both finite.
    public static double ComputeRecognitionPotential(double amplitude, double recognitionProbability, bool isAnchorExcluded = false);

    /// F of ONE clone from the (own + inherited) neoantigens. Empty -> 0 (ASSUMPTION A1). beta used only by SoftWeighted (>= 0, finite).
    public static double ComputeCloneFitness(IReadOnlyCollection<FitnessNeoantigen> neoantigens,
        NeoantigenAggregation aggregation = NeoantigenAggregation.MaxRecognitionPotential, double beta = 0);

    /// n(tau) = sum X exp(F tau) / sum X   (N(tau)/N(0); equals eq. (1) for sum X = 1). tau >= 0, X >= 0 with sum > 0.
    public static double ComputeRelativePopulationSize(IReadOnlyList<double> frequencies, IReadOnlyList<double> fitnesses, double tau = TimeScale);

    /// <F> = sum X F / sum X (eq. 19).
    public static double ComputeAverageFitness(IReadOnlyList<double> frequencies, IReadOnlyList<double> fitnesses);

    /// exp(F tau) (eq. 18, strictly clonal tumour).
    public static double ComputeHomogeneousPopulationSize(double fitness, double tau = TimeScale);

    /// X exp(F tau) / sum (frequency of each clone after time tau, from eqs. 3-4).
    public static IReadOnlyList<double> PredictCloneFrequencies(IReadOnlyList<double> frequencies, IReadOnlyList<double> fitnesses, double tau = TimeScale);

    /// Whole tumour: validates the tree (unique ids, parents exist, no cycle; forests accepted: A2), gives every clone the
    /// neoantigens of itself and all ancestors, computes F per clone, n(tau), <F>, predicted frequencies, dominant clone
    /// (largest predicted frequency; ties -> first in the input list: A2/A4).
    public static TumorFitness EvaluateTumor(IReadOnlyList<FitnessClone> clones, double tau = TimeScale,
        NeoantigenAggregation aggregation = NeoantigenAggregation.MaxRecognitionPotential, double beta = 0);

    /// sum w_t n_t / sum w_t (Methods: five best trees weighted proportionally to their likelihood; A3).
    public static double AverageOverTrees(IReadOnlyList<double> relativePopulationSizes, IReadOnlyList<double> likelihoodWeights);

    /// Convenience (Delegate): A = ONCO-IMMUNOGEN-001 amplitude (eps 0.0003), R = its recognition probability against
    /// `epitopes` (exhaustive gapless BLOSUM62, a, k), exclusion = its anchor rule on wild type vs mutant. Kd <= 0 -> throws.
    public static FitnessNeoantigen ScoreNeoantigen(string id, string mutantPeptide, string wildTypePeptide,
        double kdMutantNm, double kdWildTypeNm, IReadOnlyCollection<string> epitopes,
        double a = AlignmentMidpoint, double k = AlignmentSteepness);
}
```

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `ComputeRecognitionPotential` | NeoantigenFitnessModel | Canonical | oracle rows `neoantigen` + hand |
| `ComputeCloneFitness` (4 aggregations) | NeoantigenFitnessModel | Canonical | eqs. 2, 6, 16, 17; hand H7 |
| `ComputeRelativePopulationSize`, `ComputeAverageFitness`, `ComputeHomogeneousPopulationSize`, `PredictCloneFrequencies` | NeoantigenFitnessModel | Canonical | eqs. 1/4, 19, 18, 3-4; hand H4-H6 |
| `EvaluateTumor` | NeoantigenFitnessModel | Canonical | oracle rows `tumor` (inheritance, tree) |
| `AverageOverTrees` | NeoantigenFitnessModel | Canonical | weighted mean (A3) |
| `ScoreNeoantigen` | NeoantigenFitnessModel | Delegate | calls ONCO-IMMUNOGEN-001; 1-2 tests |

Input contract (all methods): null lists / strings -> `ArgumentNullException`; empty clone list, negative or non-finite frequency, zero total frequency, unequal list lengths, duplicate clone id, unknown parent id, cycle, tau < 0 or non-finite, beta < 0 or non-finite (when used), amplitude < 0 or non-finite, probability outside [0,1] or NaN, Kd <= 0 / non-finite, non-positive total tree weight, weight < 0 -> `ArgumentException` family (`ArgumentOutOfRangeException` for scalar range violations).

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | F <= 0 for every aggregation; F = 0 for a clone without neoantigens or with only excluded ones | Yes (A1 for the empty set) | eqs. 2, 6, 16, 17 |
| INV-2 | Adding a neoantigen to a clone never raises F (max, sum, load); softmax stays in [-max q, -mean q] | Yes | definitions |
| INV-3 | Along the tree F(child) <= F(parent) for the max, sum and load models | Yes | S1.4 (same or lower fitness than ancestors) |
| INV-4 | n(0) = 1; n(tau) = 1 for all tau when every F = 0; n non-increasing in tau when every F <= 0 | Yes | eq. 1, 4 |
| INV-5 | Homogeneous tumour: n(tau) = exp(F tau) | Yes | eq. 18 |
| INV-6 | n(tau) >= exp(tau <F>) (Jensen), equality iff all F equal on the support | Yes | convexity of exp; H6 |
| INV-7 | Predicted frequencies sum to 1 and equal X / sum X at tau = 0; sum X scale-invariant | Yes | eqs. 3-4; C5 |
| INV-8 | SoftWeighted(beta) -> Max as beta -> infinity; SoftWeighted(0) = mean of f_i; SoftWeighted non-increasing in beta | Yes | eq. 6 |
| INV-9 | RecognitionPotential = 0 iff excluded or A = 0 or R = 0; = A x R otherwise | Yes | eq. 2, S1.10 |
| INV-10 | Result is independent of the order of clones in the list and of neoantigens in a clone (dominant-clone ties excepted: A2) | Yes | sums / max are symmetric |
| INV-11 | Inclusive frequency of a root = its X + the inclusive frequencies of its children; sum over roots = sum X | Yes | tree arithmetic (S4.3) |
| INV-12 | Deterministic, pure (no state) | Yes | - |

---

## 4. Test Cases

Oracle rows are read with `OracleData.ReadRows("luksza2017_fitness_oracle.jsonl")`. Comparison helper: `|a - b| <= 1e-12 * max(|a|, |b|) + 1e-300` for closed-form double arithmetic (python and .NET `Math.Exp`/`Math.Log` agree to a few ulp; no randomness, no wall clock).

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Published constants | `AlignmentMidpoint`, `AlignmentSteepness`, `TimeScale`, `WildTypePseudocount`, `MaxMutantKdNm` | 26, 4.86936, 0.09, 0.0003, 500 exactly; corpus `meta` row repeats a, k, tau, eps | S1.7-S1.9, S3.1-S3.2 |
| M2 | Recognition potential, oracle | all 66 `neoantigen` rows: `ComputeRecognitionPotential(A, R_gapless_exhaustive, excluded == 1)` | equals row `potential`; excluded rows exactly 0.0; 12 designed rows cover pos 2 wt A, I (kept) and D, G, P, C (excluded), pos 9 wt L (kept) and K, S (excluded) | S3.2-S3.3, S1.10, S4.2 |
| M3 | Recognition potential, hand | A = 1/0.09, R = 1 -> 11.1111...; excluded with A = 131.6, R = 1 -> 0; A = 0 or R = 0 -> 0; R = 1 / A = 131.59765563332104 -> same | exact | H3, H4, INV-9 |
| M4 | Clone fitness, max model | potentials (1, 3) -> -3; single neoantigen (A=2, R=0.5) -> -1; one excluded + one 0.4 -> -0.4; all excluded -> 0 | exact | eq. 2, H7 |
| M5 | Other aggregations, hand | q = (1, 3): sum -4; load -2; SoftWeighted beta = 0 -> -2; beta = 1 -> -2.7615941559557653; beta = 5 -> -2.999909204262595; load with an extra excluded neoantigen (A = 9, R = 0.25) still -2 (excluded are not neoantigens of the model, A5), with an extra R = 0 non-excluded neoantigen -3 | within 1e-12 | eqs. 6, 16, 17; H7; C2; A5 |
| M6 | Tumour, oracle | all 10 `tumor` rows x every listed tau x models `max`, `sum`, `load`, `softmax_<beta>`: per-clone F (own + ancestors' neoantigens), n, <F>, predicted frequencies, dominant clone id | match the oracle (relative 1e-12) | eqs. 1-6, 16-19 (oracle = paper equations in python) |
| M7 | Hand tumours | H4: single clone q = 1/0.09 -> n = e^-1 = 0.36787944117144233; H5: X = (0.6, 0.4), q = (1/0.09, none) -> n = 0.6207276647028654, <F> = -6.666666666666667, predicted (0.3555950173551955, 0.6444049826448045); H6 Jensen | within 1e-12 | S1.1, S1.9, H4-H6 |
| M8 | Inheritance | `chain-inheritance` oracle row: clone 3 (own 3 neoantigens) has fitness = -max(own + clone 2's + clone 1's); child F <= parent F; hand tree root{q=2} -> child{} -> grandchild{} gives F = -2 for all three | exact | S1.4, S4.3 |
| M9 | Boundary dynamics | n(tau = 0) = 1 for every `tumor` row; all-zero F gives n = 1 at tau = 0.09, 5, 100; homogeneous `ComputeHomogeneousPopulationSize(F, tau) = exp(F tau)` | exact / 1e-12 | eq. 1, 18; INV-4, INV-5 |
| M10 | Soft weighting limits | `chain-inheritance`: beta = 10 within 1e-6 of the max model's F; beta = 0 equals the mean of f_i; max <= softmax(beta) <= -mean ordering (F values); `softmax_<beta>` oracle rows | as stated | eq. 6; C2; INV-8 |
| M11 | Predicted frequencies and dominant clone | sum = 1 (1e-12); equals X / sum X at tau = 0; `two-clones-hand`: dominant clone 1 at tau = 0, clone 2 at tau = 0.09 | exact | eqs. 3-4; H5; A4 |
| M12 | Input contract | every case of the "Input contract" paragraph throws the stated exception type; valid edge: X = 0 clone allowed, sum X > 0 | throws / returns | C5, C6 |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | AverageOverTrees | sizes (0.5, 0.7), weights (3, 1) -> 0.55; equal weights = plain mean; weights scaled by 10 give the same; total weight 0 / negative weight / length mismatch throw | exact | S1.11; ASSUMPTION A3 |
| S2 | Unnormalised frequencies | `unnormalised-frequencies` oracle row (sum X = 0.5): ratio form; scaling all X by a constant leaves n and predicted frequencies unchanged | exact | C5, S1.2 |
| S3 | Empty neoantigen set | clone without neoantigens -> F = 0 (all four aggregations); neutral branch keeps its X in n | exact | ASSUMPTION A1, C3 |
| S4 | Monotonicity sweep | adding neoantigens never raises F; n non-increasing in tau for F <= 0 over tau in {0, 0.09, 0.5, 2}; softmax F non-increasing in beta; load model F = -count over 0..10 neoantigens | holds | INV-2, INV-4, INV-8 |
| S5 | Inclusive frequency | `branching-with-neutral-branch` and chain trees: leaf inclusive = X; root inclusive = sum X; each node = X + children's inclusive | exact | INV-11, S4.3 |
| S6 | Numerics | potentials 1e-15 .. 1e3, F = -1465.789 at tau = 0.09 and tau = 5: finite, no NaN, predicted frequency 1.5e-58 (oracle row), softmax with beta = 1000 finite | finite / oracle | C7 |
| S7 | Dominant neoantigen | max model reports the id of the largest-potential neoantigen (own or inherited); tie -> first in order ancestors-first; not max model -> null; clone without neoantigens -> null | exact | eq. 2 ("dominant neoantigen") |
| S8 | `ScoreNeoantigen` delegation | 47 `original_complete` oracle neoantigens (corpus epitopes): A, R, exclusion and potential equal the ORIGINAL code's values (relative 1e-9); Kd <= 0 throws | exact | S3.2-S3.5; WAITING ON ONCO-IMMUNOGEN-001 types |
| S9 | Order independence | permuting clone order and neoantigen order leaves n, <F>, per-clone F unchanged (dominant clone unless tied) | exact | INV-10 |
| S10 | Tree validation | duplicate id, unknown parent, self-parent, 2-cycle, forest of two roots (accepted) | throws / accepted | A2 |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Hand-off: published table | owner's machine, xlsx path via environment variable: recompute the 774 clone fitness values from the Supplementary Data 4 columns (A, R, recognition potential) and n(0.09) per tumour from the exclusive frequency columns; difference 0.0 for F | documented in the hand-off package, not part of CI (patient-derived, 24 MB) | S4.1 |
| C2 | Divergence property | the 19 `original_complete == false` rows: exhaustive R >= original R (BLAST can only miss epitopes) | holds | C1 of the Evidence (data property) |
| C3 | Jensen sweep | random trees (seeded): n(tau) >= exp(tau <F>) | holds | INV-6 |
| C4 | Eq. (6) vs eq. (16) distinction | q = (2, 2, 2): softmax beta = 0 = -2 (mean), sum = -6 | exact | C2 |
| C5 | Single-neoantigen equivalence | one neoantigen: max = sum = softmax(any beta) = -(A R); load = -1 | exact | definitions |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No existing tests for the fitness model (the unit does not exist yet). `ONCO-NEO-001` tests cover peptide-window generation only; the Calis / IEDB immunogenicity corpus belongs to NEO-TCR-001.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1-M12, S1-S10, C1-C5 | ❌ Missing | new unit |

### 5.3 Consolidation Plan

- **Canonical files** (one per canonical feature, `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/`, namespace `Seqeron.Genomics.Tests.Unit.Oncology`): `NeoantigenFitnessModel_ComputeRecognitionPotential_Tests.cs` (M1, M2, M3), `NeoantigenFitnessModel_ComputeCloneFitness_Tests.cs` (M4, M5, M10, S3, S4, S7, C4, C5), `NeoantigenFitnessModel_PopulationDynamics_Tests.cs` (M9, M7 hand, M11, S2, S6, C3), `NeoantigenFitnessModel_EvaluateTumor_Tests.cs` (M6, M8, M12, S5, S9, S10), `NeoantigenFitnessModel_AverageOverTrees_Tests.cs` (S1), `NeoantigenFitnessModel_ScoreNeoantigen_Tests.cs` (S8, C2). Header comment of each: unit id, Evidence path, TestSpec path, `Source:` lines (doi 10.1038/nature24473; the Supplementary Data 7 URL).
- **Remove:** none.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| the six files above | Canonical | to be filled at U4 |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1-27 | M1-M12, S1-S10, C1-C5 | ❌ Missing | to be implemented at U4 (tests first, red) | ⏳ Pending |

**Total items:** 27 (12 MUST, 10 SHOULD, 5 COULD)

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| all | ⏳ | filled after U5 |

---

## 6. Assumption Register

**Total assumptions:** 5

| # | Assumption | Used In |
|---|-----------|---------|
| A1 | A clone with no neoantigen (own or inherited, or only excluded ones) has F = 0; eq. (2) is undefined for the empty set and the published table omits such clones. | M4 (all excluded), S3, INV-1 |
| A2 | The clone list may be a forest (several roots); dominant-clone ties are broken by input order. | S10, M11 (unambiguous cases only), S9 |
| A3 | Tree weights are the caller's non-negative likelihood numbers, normalised to sum 1 (the paper does not say likelihood or log-likelihood). | S1 |
| A4 | "Dominant clone" = largest predicted frequency X exp(F tau)/sum (derived from eqs. 3-4; the paper prints "dominant neoantigen", not a dominant-clone rule). | M11, M6 (dominantClone field) |
| A5 | The load model (eq. 17) counts the clone's neoantigens that are not anchor-excluded (S1.10 removes excluded ones from the model calculation); an R = 0 neoantigen counts. | M5, M6 (`load`, tumour `excluded-and-zero-R`) |

(The oracle's `dominantClone` field and its tie rule - smallest index - implement A2/A4/A5 exactly as proposed; they are conventions of this unit, labelled as such.)

---

## 7. Open Questions / Decisions

1. **LOAD model and excluded neoantigens (M5, tumour `excluded-and-zero-R`).** Eq. (17) counts "the number of neoantigens in clone alpha" and S1.10 says excluded neoantigens do not contribute to the fitness model calculation; the model therefore counts neoantigens with `IsAnchorExcluded == false` (a neoantigen with R = 0 is still a neoantigen and counts). This reading of two printed sentences is ASSUMPTION A5 and is flagged for the independent Stage A/B check; the oracle (`clone_fitness(..., "load")`) and the tumour row `excluded-and-zero-R` pin it.
2. **File placement:** `NeoantigenFitness.cs` (new) vs the shared `NeoantigenImmunogenicity.cs` of the README B31 row: lead decides; no API change.
3. **ONCO-IMMUNOGEN-001 member names** (`MhcAmplitude`, `RecognitionProbability`, `IsAnchorExcluded`) are taken from its Evidence; `ScoreNeoantigen` follows its TestSpec when it lands.
4. **MCP (U7):** one tool `onco_neoantigen_fitness` (server `Seqeron.Mcp.Oncology`, B34): JSON clone tree + neoantigen list in, `TumorFitness` out; neoantigen epitope sets via workspace handle (MCP-WORKSPACE-001). Research-grade disclaimer in the description.
5. **LIMITATIONS.md:** proposal text is in the Evidence file ("LIMITATIONS.md proposal"); the 2022 model is intentionally not implemented (ACRRI terms).
6. **Oracle data policy:** the corpus holds synthetic neoantigens + 154 IEDB epitope records (CC BY 4.0, cited); the original code is not committed (no licence file); the real Supplementary Data 4 is used only by `--verify-published` and by the hand-off test C1.
<!-- If any remain ❌ or ⚠, the Test Unit cannot be ☑ Complete. -->
