# Test Specification: ONCO-IMMUNOGEN-001

**Test Unit ID:** ONCO-IMMUNOGEN-001
**Area:** Oncology
**Algorithm:** Neoepitope immunogenicity features: differential agretopicity (DAI / agretopicity / MHC amplitude), foreignness (TCR-recognition probability vs pathogen epitopes), dissimilarity to the self-proteome, kernel similarity to the wild type, anchor rule, published threshold combinations
**Status:** ☐ In Progress
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

Research-grade, alpha, not for clinical or diagnostic use (to be repeated in the XML summary of every public member).

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| S1 | Duan et al. (2014) J Exp Med 211:2231 - DAI | 1 | https://doi.org/10.1084/jem.20141308 (PMC4203949) | 2026-12-23 |
| S2 | Luksza et al. (2017) Nature 551:517 - amplitude A, recognition R | 1 | https://doi.org/10.1038/nature24473 (PMC6137806) | 2026-12-23 |
| S3 | Richman et al. (2019) Cell Syst 9:375 - dissimilarity, IEDB score, ADN | 1 | https://doi.org/10.1016/j.cels.2019.08.009 (PMC6813910) | 2026-12-23 |
| S4 | Wells et al. (2020) Cell 183:818 - agretopicity, foreignness | 1 | https://doi.org/10.1016/j.cell.2020.09.015 (PMC7652061) | 2026-12-23 |
| S5 | Bjerregaard et al. (2017) Front Immunol 8:1566 - similarity to normal peptide, IB ratio | 1 | https://doi.org/10.3389/fimmu.2017.01566 (PMC5694748) | 2026-12-23 |
| S6 | Shen et al. (2012) arXiv:1205.6031 - string kernel, BLOSUM62-2 (Table 8) | 1 | https://arxiv.org/abs/1205.6031 | 2026-12-23 |
| S7 | NeoPredPipe (executed), antigen.garnish 2.3.1 (read), LukszaLab/NeoantigenEditing (read), pVACseq docs | 3 | see Evidence S7 | 2026-12-23 |

Evidence file: `docs/Evidence/ONCO-IMMUNOGEN-001-Evidence.md`. Oracle: `tools/review/oracles/B31/immunogenicity_oracle.py` -> `TestData/Immunogenicity/immunogenicity_oracle.jsonl.gz` (336 rows; add `<EmbeddedResource Include="TestData\Immunogenicity\*.jsonl.gz" />` to `Seqeron.Genomics.Tests.csproj`, loaded with `OracleData.ReadRows("immunogenicity_oracle.jsonl")`).

### 1.2 Key Evidence Points

1. Duan DAI = score(mutant) - score(wild type) of the predictor (NetMHC 3.0 PWM), positive = mutant binds better - S1.
2. Amplitude A = (Kd_wt / Kd_mut) x 1 / (1 + 0.0003 Kd_wt); mutant 500 nM cutoff; anchor rule positions 2 and 9 - S2.
3. R = sum_e exp(-k(a-|s,e|)) / (1 + sum_e ...), gapless BLOSUM62 local alignment, a = 26, k = 4.87 (4.86936 in code); R = 0 when nothing aligns - S2, S4, S7.
4. Dissimilarity = 1 - R_self, a = 32, same k, alignments >= 6 residues, "high" > 0.75; IEDB score "high" > 0.9; CDN < 50 nM, ADN DAI > 10, binders < 500 nM - S3.
5. Agretopicity = IC50_mut / IC50_wt; TESLA recognition = agretopicity < 0.1 or foreignness > 1e-16 - S4.
6. Normal-peptide similarity = correlation-normalised Shen kernel on BLOSUM62-2 (beta, all k); IB ratio EL%Rank_wt / EL%Rank_mut >= 1.2 - S5, S6.

### 1.3 Documented Corner Cases

- Non-hydrophobic WT residue at position 2 or 9: excluded (S2). Indels: no anchor rule (S7).
- No aligned epitope: R = 0; no aligned self sequence: dissimilarity = 1 (paper scale and formula; the antigen.garnish no-hit value 0 contradicts its own documentation) - S3, S7.
- Alignments shorter than 6 dropped for dissimilarity - S3.
- Gapless required (S2, S4); the gapped SW rescoring of the reference tools differs only for insertion variants (Evidence corner case 4).

### 1.4 Known Failure Modes / Pitfalls

1. Dividing by Kd_mut = 0 or using Kd <= 0 - undefined (formula).
2. Uncorrected amplitude explodes for very large Kd_wt (S2: the pseudocount).
3. exp overflow for high scores: use log-sum-exp (references `logSum`).
4. Thresholds are tied to the predictor (NetMHC 3.0 / 3.4, NetMHCpan 4.0) - transfer to MHCflurry is approximate (LIMITATIONS proposal in Evidence).

---

## 2. Canonical Methods Under Test

New file `src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/NeoantigenImmunogenicity.cs`, namespace `Seqeron.Genomics.Oncology`, `public static class NeoantigenImmunogenicity` (the checklist name `OncologyAnalyzer.ScoreNeoepitopeImmunogenicity` is superseded: B31 owns the new file, `OncologyAnalyzer.Neoantigen.cs` is owned by B26 and is not edited).

```csharp
public static class NeoantigenImmunogenicity
{
    // published constants (each cited in its XML doc)
    public const double LukszaA = 26.0;                    // S2, S4
    public const double LukszaK = 4.86936;                 // S7 code default; paper rounds to 4.87
    public const double SelfDissimilarityA = 32.0;         // S3
    public const int    MinSelfAlignmentLength = 6;        // S3
    public const double AmplitudePseudocount = 0.0003;     // S2 eps/[L]
    public const string HydrophobicResidues = "AILMFWYV";  // S7 NeoPredPipe
    public const double ShenPeptideBeta = 0.11387;         // S6 (ASSUMPTION A1 as default)
    public const double ClassicalNeoantigenAffinityNm = 50.0;   // S3 CDN
    public const double NeoantigenBinderAffinityNm = 500.0;     // S2, S3
    public const double AlternativelyDefinedDai = 10.0;         // S3 ADN
    public const double IedbHighScore = 0.9;                    // S3
    public const double HighDissimilarity = 0.75;               // S3
    public const double RecognizedAgretopicityBelow = 0.1;      // S4
    public const double RecognizedForeignnessAbove = 1e-16;     // S4
    public const double ImprovedBindingRankRatio = 1.2;         // S5

    public readonly record struct UngappedAlignment(int Score, int Length, int QueryStart, int SubjectStart);

    public readonly record struct NeoepitopeImmunogenicityFeatures(
        string MutantPeptide, string WildTypePeptide,
        double MutantAffinityNm, double WildTypeAffinityNm,
        double Agretopicity, double MhcAmplitude, double DifferentialAgretopicityLog,   // ln(Kd_wt/Kd_mut)
        double Foreignness, double? DissimilarityToSelf, double KernelSimilarityToWildType,
        bool AnchorExcluded,
        bool IsClassicalNeoantigen, bool IsAlternativelyDefinedNeoantigen,
        bool IsIedbHigh, bool IsHighDissimilarity, bool IsTeslaRecognized);

    public static int Blosum62Score(char a, char b);                                    // 20 canonical letters, case-insensitive
    public static UngappedAlignment BestUngappedAlignment(string query, string subject);
    public static double RecognitionProbability(IEnumerable<double> alignmentScores, double a = LukszaA, double k = LukszaK);
    public static double Foreignness(string peptide, IEnumerable<string> pathogenEpitopes, double a = LukszaA, double k = LukszaK);
    public static double DissimilarityToSelf(string peptide, IEnumerable<string> selfSequences,
                                             double a = SelfDissimilarityA, double k = LukszaK, int minAlignmentLength = MinSelfAlignmentLength);
    public static double MhcAmplitude(double kdMutantNm, double kdWildTypeNm, double pseudocount = AmplitudePseudocount);
    public static double MhcAmplitudePseudocountExact(double kdMutantNm, double kdWildTypeNm, double pseudocount = AmplitudePseudocount); // NeoPredPipe form
    public static double Agretopicity(double ic50MutantNm, double ic50WildTypeNm);                     // Wells: mutant / wild type
    public static double DifferentialAgretopicityIndex(double mutantScore, double wildTypeScore);       // Duan: mutant - wild type
    public static double BindingRankRatio(double rankWildType, double rankMutant);                      // Bjerregaard
    public static bool   IsImprovedBinding(double rankWildType, double rankMutant);                     // ratio >= 1.2
    public static bool   IsAnchorExcluded(string wildTypePeptide, string mutantPeptide);                // Luksza
    public static double KernelSimilarity(string f, string g, double beta = ShenPeptideBeta);           // Shen K^3
    public static NeoepitopeImmunogenicityFeatures Evaluate(string mutantPeptide, string wildTypePeptide,
        double mutantAffinityNm, double wildTypeAffinityNm,
        IReadOnlyCollection<string> pathogenEpitopes, IReadOnlyCollection<string>? selfSequences = null,
        double kernelBeta = ShenPeptideBeta);
}
```

Exceptions: `ArgumentNullException` for null arguments; `ArgumentException` for empty strings, letters outside the 20 canonical amino acids (X, B, Z, *, gaps), differing lengths / equal peptides in `IsAnchorExcluded`; `ArgumentOutOfRangeException` for Kd / IC50 <= 0 or NaN, k <= 0 or NaN, pseudocount < 0, `minAlignmentLength` < 1, beta <= 0. Sequences are upper-cased (references). Pure functions; no state; each XML summary cites its sources and carries the research-grade statement.

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `BestUngappedAlignment` | NeoantigenImmunogenicity | Canonical | max-scoring gapless local segment over all diagonals, BLOSUM62 (S2) |
| `RecognitionProbability` | NeoantigenImmunogenicity | Canonical | R = sum / (1 + sum), log-sum-exp; empty -> 0 (S2, S7); reused by ONCO-NEOFITNESS-001 |
| `Foreignness` | NeoantigenImmunogenicity | Canonical | one best gapless score per epitope -> `RecognitionProbability` (S2, S4) |
| `DissimilarityToSelf` | NeoantigenImmunogenicity | Canonical | 1 - R_self, a = 32, min length 6 (S3) |
| `MhcAmplitude` | NeoantigenImmunogenicity | Canonical | (Kd_wt/Kd_mut)/(1 + eps Kd_wt) (S2); reused by ONCO-NEOFITNESS-001 |
| `MhcAmplitudePseudocountExact` | NeoantigenImmunogenicity | Canonical | NeoPredPipe `correctWT` form (S7) |
| `Agretopicity`, `DifferentialAgretopicityIndex`, `BindingRankRatio`, `IsImprovedBinding` | NeoantigenImmunogenicity | Canonical | S4, S1, S5 |
| `IsAnchorExcluded` | NeoantigenImmunogenicity | Canonical | S2, S7 |
| `KernelSimilarity` | NeoantigenImmunogenicity | Canonical | S6 with BLOSUM62-2 = Shen Table 8 (hard-coded, published) |
| `Blosum62Score` | NeoantigenImmunogenicity | Delegate/Internal | one canonical BLOSUM62 table: reuse `ProteinAligner.Score` of the Alignment project if the Oncology project may reference it, else the table of `MhcflurryAffinityPredictor` (DUP_MAP check before writing a third copy); tested through the oracle row either way |
| `Evaluate` | NeoantigenImmunogenicity | Delegate | smoke: assembles the canonical results and the threshold flags |

Not implemented here (declared): proteome-wide minimum DAI of Richman 2019; Luksza 2022 epitope-distance cross-reactivity (`logC`); clone fitness (ONCO-NEOFITNESS-001); any neural immunogenicity model.

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | `BestUngappedAlignment(q, s).Score == BestUngappedAlignment(s, q).Score` and `Length` equal | Yes | symmetry of BLOSUM62 and of the definition |
| INV-2 | Score >= 0; Score = 0 implies Length = 0; Length <= min(\|q\|, \|s\|) | Yes | local alignment definition |
| INV-3 | `BestUngappedAlignment(p, p).Score` = sum of BLOSUM62 diagonal | Yes | hand computation (GILGFVFTL = 45) |
| INV-4 | 0 <= R <= 1; R is non-decreasing when a score is added; R(single score = a) = 0.5; R(empty) = 0 | Yes | S2 formula |
| INV-5 | `DissimilarityToSelf = 1 - R_self` and is non-increasing when a self sequence is added | Yes | S3 |
| INV-6 | `MhcAmplitude(k, w, 0) = w / k`; with eps > 0 it is strictly below `w / k` | Yes | S2 |
| INV-7 | `Agretopicity(m, w) = 1 / MhcAmplitude(m, w, 0)` (the ratio is the inverse of the uncorrected amplitude) | Yes | S4 vs S2 / pVACseq fold change |
| INV-8 | `DifferentialAgretopicityIndex(a, b) = -DifferentialAgretopicityIndex(b, a)` | Yes | difference |
| INV-9 | `KernelSimilarity(f, g)` is symmetric, in (0, 1], and 1 when f = g | Yes | S6 correlation normalisation |
| INV-10 | `Foreignness` result is independent of epitope order and duplicates change it only by the duplicate's weight (sum over the supplied list) | Yes | sum over e |
| INV-11 | `IsAnchorExcluded` is false when the first mismatch is at a position other than 2 or 9, or the WT residue there is in `HydrophobicResidues` | Yes | S2, S7 |

---

## 4. Test Cases

Tests live in `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/`, namespace `Seqeron.Genomics.Tests.Unit.Oncology`, one file per feature: `NeoantigenImmunogenicity_Alignment_Tests.cs`, `_Foreignness_Tests.cs`, `_DissimilarityToSelf_Tests.cs`, `_Agretopicity_Tests.cs` (amplitude, DAI, ratio, IB), `_AnchorRule_Tests.cs`, `_KernelSimilarity_Tests.cs`, `_Evaluate_Tests.cs`. Every expected value comes from the oracle file (row kind in brackets), a published table (Duan Table 5, Shen Table 8) or a hand computation of the Evidence file. Tolerances: `Within(1e-12)` relative for the exp / log-sum-exp results, exact for integers, 1e-9 for the kernel (the oracle uses the same 4-decimal Table 8).

### 4.1 MUST Tests (Required - every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | BLOSUM62 table | all 400 canonical pairs [`blosum62`] | equals Biopython BLOSUM62 | S2 (BLOSUM62), oracle |
| M2 | Gapless best alignment, oracle | 260 `align` rows: score and length | `gapless`, `gapless_len` | S2 gapless, oracle |
| M3 | Identity and corner pairs | [`align_pair`]: identical QLAKRFSRG -> 44 / 9; no positive AAAAAAAAA vs WWWWWWWWW -> 0 / 0; ACDEF vs FEDCA -> 9 / 1; GILGFVFTL vs itself 45 | exact | hand computation (Evidence), oracle |
| M4 | Insertion variant is gapless | QLAKRFMSRG vs QLAKRFSRG -> 29, 6 residues (a gapped SW would give 33) | 29 / 6 | S2, S4 "gapless"; Evidence corner case 4 |
| M5 | R from scores | one score = 26 -> 0.5; empty -> 0; scores {45} -> 1; {26,26} -> 2/3 | exact within 1e-12 | S2 formula; hand computation |
| M6 | Foreignness, oracle | 23 `foreignness` peptides vs the 20 epitopes, a 26, k 4.86936: R | within 1e-12 relative | S2, S4, S7.1/S7.3, NeoPredPipe run |
| M7 | Foreignness boundary values | YLQEITWLL -> 0.5 (best score 26), GSMGFLGTL (25) -> 0.0076198, KLVNLTINAN (27) -> 0.9923802; epitope itself -> 1; AAAAAAAAA -> 1.9e-32 | oracle | S2 |
| M8 | Dissimilarity, oracle | 14 `dissimilarity` rows (self sets `full`, `no_score35`) | 1 - R_self within 1e-12 | S3, S7.3 |
| M9 | Dissimilarity minimum length | AWWWWWAAA vs the self set: best score 55 over 5 residues -> dropped -> 1.0; with `minAlignmentLength = 1` -> 0.0 | exact | S3 (length 6) |
| M10 | Dissimilarity empty / no alignment | empty self list -> 1.0; HHHHHHHHH -> 1.0 | exact | S3 scale, formula |
| M11 | Amplitude | 7 `amplitude` rows: `A_paper` (e.g. 50 / 5000 -> 40; 200 / 400 -> 1.7857142857) | within 1e-12 relative | S2.2; hand computation |
| M12 | Amplitude pseudocount exact | `A_neopredpipe` | within 1e-12 relative | S7.2 (tool run, difference 0) |
| M13 | Agretopicity | Kd 50 / 5000 -> 0.01; 400 / 40 -> 10 | exact | S4.1 |
| M14 | Duan DAI | Table 5: (9.3, -2.3) -> 11.6, (6.8, -4.7) -> 11.5, (8.2, -5.2) -> 13.4, (12.8, 1.2) -> 11.6 | within 1e-12 | S1 Table 5 |
| M15 | Binding rank ratio / IB | (1.2, 1.0) -> 1.2, IB true; (1.19, 1.0) false; (2.0, 0.5) -> 4, true | exact | S5.2 |
| M16 | Anchor rule | 8 `anchor` rows | weight 0 <=> IsAnchorExcluded | S2.5, S7.2 |
| M17 | Kernel similarity, oracle | 10 `shen_kernel` + `shen_kernel_beta` rows | within 1e-9 | S6 |
| M18 | Kernel hand value | 1-mers at beta = 1: K^(A,W) = 0.4165 / sqrt(3.9029 x 38.1078) = 0.034150 (Shen Table 8 entries A-A, W-W, A-W) | within 1e-6 | S6 Table 8; hand computation |
| M19 | Threshold constants | every `const` equals its published value | exact | S2-S5 |
| M20 | Evaluate flags | mutant 50 nM / WT 5000 nM, foreignness 1 (epitope-like), no self: Agretopicity 0.01 < 0.1 -> TeslaRecognized; Classical false (50 not < 50); ADN true (A = 40 > 10, 50 < 500); IedbHigh true; HighDissimilarity false (no self) | exact | S3.5, S4.1 |
| M21 | Evaluate TESLA OR | agretopicity 0.5 and foreignness 1e-17 -> not recognised; agretopicity 0.05 -> recognised; foreignness 1e-15 -> recognised | exact | S4.1 (strict inequalities) |
| M22 | Binder gate | mutant 600 nM: IsIedbHigh / IsAlternativelyDefined / IsHighDissimilarity false even when the scores pass; IsTeslaRecognized unaffected | exact | S3 (500 nM for all except CDNs), S4 (property of the peptide) |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Symmetry INV-1 | oracle pairs reversed | equal | INV-1 |
| S2 | Bounds and monotonicity INV-4, INV-5 | adding a score / epitope / self sequence | R non-decreasing, dissimilarity non-increasing | formula |
| S3 | Amplitude invalid input | Kd <= 0, NaN, pseudocount < 0 | ArgumentOutOfRangeException | input contract |
| S4 | Peptide validation | null, empty, `X`, `*`, `-` letters | ArgumentNullException / ArgumentException; lowercase accepted and equal to upper | references upper-case |
| S5 | Parameter validation | k <= 0, NaN a, minAlignmentLength < 1, beta <= 0 | ArgumentOutOfRangeException | input contract |
| S6 | `MhcAmplitudePseudocountExact` vs paper form | the 7 Kd rows | relative difference <= 3.1e-4 | S7.2 oracle rows |
| S7 | Stability | scores {120, 130}, k 4.87 | R = 1, no overflow / NaN | log-sum-exp |
| S8 | Anchor rule inputs | equal peptides, different lengths, multi-substitution (first mismatch decides) | throws / first mismatch | ASSUMPTION A5 |
| S9 | R at k 4.87 | the 23 `foreignness` rows `R_k487` | absolute difference to `R` <= 1e-5 | S2 (4.87) vs S7 (4.86936) |
| S10 | Peptide longer than the epitope | 10-mer vs 9-mer epitope, 11-mer ESLKTFEQVTE self score 53 | oracle rows | S2 |
| S11 | Evaluate null handling | null epitope collection -> ArgumentNullException; null self -> `DissimilarityToSelf == null`, flag false | exact | contract |
| S12 | Kernel input contract | empty, non-canonical letters, different lengths allowed (Shen: lengths may differ) | ok / throws | S6 |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | INV-7, INV-8 sweep | random Kd / scores (fixed seed) | identities hold | algebra |
| C2 | INV-10 order independence | shuffled epitope list (fixed seed) | identical R | sum |
| C3 | Kernel symmetry and range | all 10 oracle pairs and reversals | symmetric, in (0, 1] | S6 |
| C4 | Foreignness vs self | R({e}) >= R({mutated e}) | holds | alignment score drops after a substitution |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No existing tests for these members (new unit). The existing `OncologyAnalyzer_*Neoantigen*` tests and `MhcflurryAffinityPredictor` tests do not cover immunogenicity features.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1-M22, S1-S12, C1-C4 | ❌ Missing | new unit |

### 5.3 Consolidation Plan

- **Canonical files:** the seven files of section 4 under `Unit/Oncology/`. The file `OncologyAnalyzer_NeoepitopeImmunogenicity_Tests.cs` named in the old checklist row is not created.
- **Remove:** none.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| `NeoantigenImmunogenicity_*_Tests.cs` (7 files) | Canonical | to be filled in U4 |

### 5.5 Phase 7 Work Queue / 5.6 Post-Implementation Coverage

To be filled in U4/U5 (tests-first, then code).

---

## 6. Assumption Register

**Total assumptions:** 6 (Evidence "Assumptions" A1-A6; item 7 there is a choice)

| # | Assumption | Used In |
|---|-----------|---------|
| A1 | Kernel beta default = Shen's fitted 0.11387 (Bjerregaard does not report beta / k range); all k from 1 to min length | M17, M18, S12 |
| A2 | Among equal-score gapless segments the longest is reported | M2, M9 (length only) |
| A3 | The 6-residue minimum applies to the best gapless alignment of the whole peptide against each self sequence | M8, M9 |
| A4 | Richman's "DAI > 10" (ADN) uses the Luksza-corrected ratio | M20, M22 |
| A5 | Anchor rule on multi-substitution peptides: first mismatching position decides | S8 |
| A6 | Hydrophobic set `AILMFWYV` from NeoPredPipe | M16 |

Invariants all marked verifiable (no `ASSUMPTION` invariants).

---

## 7. Open Questions / Decisions

1. **k = 4.86936 vs 4.87.** Paper and Wells print 4.87; all three reference implementations use 4.86936. The constant is the code value; the oracle also stores 4.87 (S9 shows the difference is below 1e-5 absolute). Decision for the owner only if a clinical-grade claim were ever made (not applicable).
2. **Gapless vs gapped re-alignment.** The unit follows the paper (gapless). A caller wanting the tool behaviour needs `SequenceAligner` local alignment (gap open 11, extend 1); not offered here to avoid a second alignment implementation (rule 3).
3. **NEO-SELF-001 index.** `DissimilarityToSelf` is a brute-force scan over caller-supplied sequences. A proteome-scale run is expected to use the protein multi-string index of NEO-SELF-001 to restrict subjects; the contract stays `IEnumerable<string>`.
4. **Reuse by ONCO-NEOFITNESS-001.** `RecognitionProbability`, `MhcAmplitude`, `BestUngappedAlignment` are the shared primitives; NEOFITNESS must not re-derive them.
5. **Proteome-wide minimum DAI (Richman).** BLOCKED by the source text (peptide extraction not specified); see the LIMITATIONS proposal in the Evidence file.
6. **MCP (U7).** Tools to be added in `Seqeron.Mcp.Oncology` by the implementer: `neoantigen_immunogenicity_features` (peptides + affinities + epitope / self handles) delegating to `Evaluate`; epitope sets and self-proteomes as workspace handles (MCP-WORKSPACE-001).
