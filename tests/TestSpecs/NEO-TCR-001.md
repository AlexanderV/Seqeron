# Test Specification: NEO-TCR-001

**Test Unit ID:** NEO-TCR-001
**Area:** Oncology (neoantigen immunogenicity; gap-analysis item 51)
**Algorithm:** TCR-recognition features of a peptide-MHC class I complex: Calis 2013 position-weighted immunogenicity score with anchor masking, per-length TCR-contact position importance, mutant-vs-wild-type TCR-facing substitution analysis
**Status:** ☐ In Progress (U3 TestSpec; no code yet)
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

Research-grade, alpha, not for clinical or diagnostic use.

---

## 1. Evidence Summary

Evidence file: `docs/Evidence/NEO-TCR-001-Evidence.md` (all points below refer to it). Oracle: the unmodified IEDB Class I Immunogenicity tool 3.0 (`tools/review/oracles/B31/neo_tcr_oracle.py`), corpus `TestData/IedbImmunogenicity/calis_class_i_v3_0.jsonl.gz` (764 rows).

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Calis et al. 2013, PLoS Comput Biol 9:e1003266 (Table 2, Suppl. Table S1, formula 1) | 1 | https://doi.org/10.1371/journal.pcbi.1003266 | 2026-12-23 |
| 2 | IEDB Class I Immunogenicity tool 3.0 (`predict_immunogenicity.py`, run as oracle) | 3 | https://downloads.iedb.org/tools/immunogenicity/3.0/IEDB_Immunogenicity-3.0.tar.gz | 2026-12-23 |
| 3 | Chowell et al. 2015 PNAS (abstract only; context, no parameters) | 1 (abstract) | https://doi.org/10.1073/pnas.1500973112 | 2026-12-23 |
| 4 | DeepImmuno repo README + MIT licence (context: not implemented) | 3 | https://github.com/frankligy/DeepImmuno | 2026-12-23 |
| 5 | pVACtools 7.1.1 wheel (context: external predictor wrappers only) | 3 | https://pypi.org/project/pvactools/7.1.1/ | 2026-12-23 |

### 1.2 Key Evidence Points

1. S(L) = sum over non-masked p of E[aa(L,p)] x I[p]; masked (anchor) positions contribute 0 — Calis 2013 formula (1), Suppl. Table S1.
2. E (20 values) and I = [NA, NA, .10, .31, .30, .29, .26, .18, NA] — Calis 2013 Suppl. Table S1 = tool constants.
3. P4-P6 are the positions with the strongest difference between immunogenic and non-immunogenic peptides — Calis 2013 abstract.
4. Default anchors P1, P2, C-terminus; 45 allele-specific masks — IEDB tool 3.0 source.
5. Length rule L > 9: weights = I[:5] + (L-9) x 0.30 + I[5:]; L < 9: first L weights — IEDB tool 3.0 source (convention, not in the paper).
6. SLFNTVATL with mask 1,2,9: 0.164 (paper), 0.16385 (tool).

### 1.3 Documented Corner Cases

Trained on 9-mers only; 8/10+ is a tool convention; allele mask uses absolute position 9; P7 significance (table * vs text p=0.06); weak classifier (AUC 0.65); invalid residue / mask > length / unknown allele rejected by the tool (Evidence "Documented Corner Cases").

### 1.4 Known Failure Modes / Pitfalls

1. Reading the score as a probability (it is a log-enrichment sum; sign matters, magnitude is not calibrated) — Calis 2013 points 2 and 9.
2. Treating default masking as correct for every allele (use allele masks where known) — Calis 2013 point 7.
3. Applying the 9-mer weights to 15+-mers — outside the paper's 8-10mer data; library range is 8-14.

---

## 2. Canonical Methods Under Test

New public static class `TcrRecognition` in namespace `Seqeron.Genomics.Oncology`, file `src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/NeoantigenImmunogenicity.cs` (the README B31 row file shared with ONCO-IMMUNOGEN-001; `TcrRecognition` is its own type, so the file may be split without API change). Every XML summary: "Research-grade, alpha, not for clinical or diagnostic use." XML sources: Calis 2013 (doi above) and IEDB Immunogenicity tool 3.0.

```csharp
public static class TcrRecognition
{
    public const int MinPeptideLength = 8;          // = OncologyAnalyzer class I window (IsValidPeptideLength)
    public const int MaxPeptideLength = 14;

    /// Calis 2013 Suppl. Table S1 (left): 20 log-enrichment scores, key = upper-case one-letter code.
    public static IReadOnlyDictionary<char, double> LogEnrichmentScores { get; }

    /// Calis 2013 Table 2 / Suppl. Table S1 (right) for a 9-mer: { 0, 0, .10, .31, .30, .29, .26, .18, 0 } (NA = 0).
    public static IReadOnlyList<double> NineMerPositionImportance { get; }

    /// Per-length position importance, index 0 = P1 (IEDB tool length rule). Length outside [8,14] -> ArgumentOutOfRangeException.
    public static IReadOnlyList<double> GetPositionImportance(int peptideLength);

    /// Default anchor positions (1-based): { 1, 2, peptideLength }.
    public static IReadOnlyList<int> GetDefaultAnchorPositions(int peptideLength);

    /// The 45 allele-specific anchor masks of the IEDB tool, key as printed by the tool (e.g. "HLA-A0201", "H-2-Kb").
    public static IReadOnlyDictionary<string, IReadOnlyList<int>> AlleleAnchorPositions { get; }

    /// Strips '*' and ':' (IEDB convention) and looks the allele up (case-sensitive, as the tool).
    public static bool TryGetAlleleAnchorPositions(string allele, out IReadOnlyList<int> anchorPositions);

    /// S = sum E x I over non-masked positions; default anchors.
    public static double CalculateImmunogenicityScore(string peptide);
    /// Explicit 1-based masked positions (replace the default mask completely, as the tool's --custom_mask).
    public static double CalculateImmunogenicityScore(string peptide, IReadOnlyCollection<int> maskedPositions);
    /// Allele-specific mask; unknown allele -> ArgumentException.
    public static double CalculateImmunogenicityScore(string peptide, string allele);

    public readonly record struct TcrFacingPosition(int Position, char Residue, double Importance, double LogEnrichment,
                                                    bool IsMasked, double Contribution);
    /// One row per residue (1-based Position); Contribution = IsMasked ? 0 : Importance x LogEnrichment.
    public static IReadOnlyList<TcrFacingPosition> GetPositionContributions(string peptide, IReadOnlyCollection<int>? maskedPositions = null);

    public readonly record struct TcrSubstitution(int Position, char WildTypeResidue, char MutantResidue,
                                                  double Importance, bool IsScoredPosition, double ScoreDelta);
    public readonly record struct TcrSubstitutionAnalysis(double WildTypeScore, double MutantScore, double DeltaScore,
                                                          IReadOnlyList<TcrSubstitution> Substitutions);
    /// Compares equal-length wild-type and mutant peptides. IsScoredPosition = !masked && Importance > 0.
    /// ScoreDelta_p = Importance_p x (E[mut] - E[wt]) for scored positions, else 0; DeltaScore = MutantScore - WildTypeScore.
    public static TcrSubstitutionAnalysis AnalyzeSubstitution(string wildTypePeptide, string mutantPeptide,
                                                              IReadOnlyCollection<int>? maskedPositions = null);
    public static TcrSubstitutionAnalysis AnalyzeSubstitution(string wildTypePeptide, string mutantPeptide, string allele);
}
```

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `CalculateImmunogenicityScore` (3 overloads) | TcrRecognition | Canonical | oracle-backed |
| `GetPositionImportance`, `GetDefaultAnchorPositions` | TcrRecognition | Canonical | table of Evidence |
| `AlleleAnchorPositions`, `TryGetAlleleAnchorPositions` | TcrRecognition | Canonical | 45 entries |
| `GetPositionContributions` | TcrRecognition | Delegate | same sum, itemised |
| `AnalyzeSubstitution` | TcrRecognition | Canonical | derived arithmetic (ASSUMPTION 2) |

Input contract (all methods): null -> `ArgumentNullException`; empty, character outside `ACDEFGHIKLMNPQRSTVWY` after upper-casing (lower case accepted as in the tool), length outside 8-14, masked position < 1 or > length, unequal lengths in `AnalyzeSubstitution`, unknown allele -> `ArgumentException` (`ArgumentOutOfRangeException` for the length / position cases).

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | Replacing the residue at a masked position leaves S unchanged | Yes | formula (1), M(H,p) = 0 |
| INV-2 | Replacing the residue at an unmasked position p by X changes S by I_p x (E[X] - E[old]) | Yes | formula (1) linearity |
| INV-3 | Sum of `Contribution` of `GetPositionContributions` = `CalculateImmunogenicityScore` (same mask) | Yes | definition |
| INV-4 | `DeltaScore` = S(mutant) - S(wild type) = sum of `ScoreDelta` | Yes | formula (1) |
| INV-5 | I_p = 0 for P1, P2 and the C-terminus (L >= 9); importance vector length = L | Yes | tool length rule |
| INV-6 | Case-insensitive input: S("slfntvatl") = S("SLFNTVATL") | Yes | tool upper-cases |
| INV-7 | Default-masked S depends only on P3..P(L-1) | Yes | default mask + I |
| INV-8 | AlleleAnchorPositions has 45 entries; each position in [1, 9] | Yes | tool source |
| INV-9 | Output is deterministic and independent of call order | Yes | pure function |

---

## 4. Test Cases

Oracle file rows are read with `OracleData.ReadRows("calis_class_i_v3_0.jsonl")`; scores compared with tolerance 6e-6 (the tool prints 5 decimals; exact arithmetic of the same constants otherwise differs by < 1e-12).

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Paper worked example | SLFNTVATL, mask {1,2,9} and allele `HLA-A*02:01` | 0.16385 (within 6e-6); also within 5e-4 of the paper's 0.164 | Calis 2013 Suppl. Table S1; tool row |
| M2 | E constants | all 20 values | exactly Table S1 (A 0.127 ... Y -0.012) | Calis 2013 S1; tool constants |
| M3 | Importance, 9-mer | `NineMerPositionImportance` | {0,0,.10,.31,.30,.29,.26,.18,0} | Calis 2013 Table 2 |
| M4 | Importance per length | `GetPositionImportance(L)` L = 8..12 | table "Per-length TCR-contact position table" (8: 0,0,.1,.31,.3,.29,.26,.18; 10: 0,0,.1,.31,.3,.3,.29,.26,.18,0; 11 and 12 with 2 and 3 extra 0.30) | IEDB tool 3.0 length rule |
| M5 | Default anchors | `GetDefaultAnchorPositions(L)` | {1,2,L} for L = 8..14 | IEDB tool 3.0 |
| M6 | Default-mask oracle | every `mode=default` row of lengths 8-14 (about 182 rows + 6 published) | equals `score` within 6e-6 | IEDB tool 3.0 output |
| M7 | Custom-mask oracle | every `mode=custom_mask` row (192) | equals `score` within 6e-6 | IEDB tool 3.0 output |
| M8 | Allele-mask oracle | every `mode=allele` row (361) via the allele overload | equals `score` within 6e-6 | IEDB tool 3.0 output |
| M9 | Allele table | `AlleleAnchorPositions` has the 45 tool entries with the tool's masks (e.g. HLA-A0201 {1,2,9}, HLA-B0801 {2,5,9}, H-2-Dd {2,3,5}, HLA-A3001 {1,3,9}); `TryGetAlleleAnchorPositions("HLA-A*02:01")` succeeds, unknown allele false | as listed | IEDB tool 3.0 source |
| M10 | Hand values | 10-mer ERWSNFDYLG = 0.02441; 8-mer ASEPFCFE = 0.18339; WWWWWWWWW = 1.03536 (0.719 x 1.44); KKKKKKKKK = -1.008 | exact within 1e-9 for the unrounded value (0.024410..., computed in the test from E x I) and 6e-6 vs the printed one | Evidence hand-computation table |
| M11 | Input contract | null; ""; "SLFNTVXTL" (X); "SLFNTVBTL" (B); 7-mer; 15-mer; mask {10} on a 9-mer; mask {0}; unknown allele "HLA-A9999"; lower case accepted | exceptions as in section 2; lower case equals upper case | oracle error rows (tool exit 1); input contract |
| M12 | AnalyzeSubstitution | with mask {1,2,9}: SLFNTVATL -> SLFNTVATK (P9 L->K) is masked: Delta 0, IsScoredPosition false; SLFNTVATL -> SLFATVATL (P4 N->A): Delta = 0.31 x (0.127 - (-0.021)) = 0.04588; MutantScore - WildTypeScore equals it; unequal lengths throw | as computed | formula (1), INV-2/4 (ASSUMPTION 2 for the record shape) |
| M13 | Contributions itemised | SLFNTVATL, mask {1,2,9}: contributions P3..P8 = 0.0380, -0.00651, 0.0378, 0.03886, 0.03302, 0.02268; masked rows 0; sum 0.16385 | as listed | Calis 2013 Suppl. Table S1 worked example |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Allele mask overrides nothing implicitly | custom mask {4,5,6} vs allele A0201 on the same peptide differ per the oracle rows; allele overload ignores any custom mask (separate overloads) | as oracle | tool: allele takes precedence |
| S2 | 10-mer allele mask uses absolute P9 | HLA-A0101 {2,3,9} on a 10-mer masks P9 not P10: oracle rows with L = 11 | oracle match (covered by M8) plus an explicit hand case | tool convention (Evidence corner case 6) |
| S3 | 8-mer weight 0.18 unused by default, used with mask {1,2} | hand value | as computed | Evidence corner case 7 |
| S4 | Sign check | all-W 9-mer > 0 > all-K 9-mer; difference = (0.719+0.700) x 1.44 | exact | E and I |
| S5 | Mutation at P4-P6 vs P7 vs P3 | per-position ScoreDelta magnitudes ordered by importance for the same residue change | ordering .31 > .30 > .29 > .26 > .18 > .10 | Calis 2013 Table 2 |
| S6 | Read-only collections | the dictionaries / lists are not mutable by callers | cast to mutable type fails or throws | API hygiene |
| S7 | Allele key strictness | "hla-a0201" unknown (case-sensitive, as the tool); "HLA-A02:01" unknown (the tool's key has "A0201"; stripping ':' gives "HLA-A0201" and is found) | as described | IEDB tool 3.0 source |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Property INV-2 sweep | random peptides (seeded), random position/residue | exact identity within 1e-12 | formula |
| C2 | Property INV-1 / INV-7 sweep | random peptides, change P1, P2, PL | S unchanged | default mask |
| C3 | Order-independence INV-9 | shuffle the order of calls | identical results | pure function |
| C4 | Error rows of the oracle | the four `kind=error` rows each correspond to an exception in the library | exception thrown for the same input | tool exit 1 |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No existing tests; `TcrRecognition` does not exist. Sibling convention: `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/`.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1-M13, S1-S7, C1-C4 | ❌ Missing | new unit |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/TcrPmhcRecognition_Tests.cs` (name from the checklist row), namespace `Seqeron.Genomics.Tests.Unit.Oncology`.
- **Remove:** none. The csproj needs `<EmbeddedResource Include="TestData\IedbImmunogenicity\*.jsonl.gz" />` (lead).

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| `TcrPmhcRecognition_Tests.cs` | Canonical | to be filled in U4 |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | M1-M13 | ❌ Missing | to implement (U4) | ☐ |
| 2 | S1-S7 | ❌ Missing | to implement (U4) | ☐ |
| 3 | C1-C4 | ❌ Missing | to implement (U4) | ☐ |

**Total items:** 3 groups  |  **Remaining:** all (U3 stage)

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| (after U5) | | |

---

## 6. Assumption Register

**Total assumptions:** 2 (declared in the Evidence)

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | Accepted length range 8-14 (class I window); weights for L != 9 follow the IEDB tool convention, not the paper; throws outside the range | M4, M6, M11 |
| 2 | `AnalyzeSubstitution` / `ScoreDelta` record shapes are derived arithmetic of formula (1); no published threshold is shipped | M12, S5, INV-4 |

---

## 7. Open Questions / Decisions

1. Chowell 2015 hydrophobicity-at-contact-residues and PRIME could not be sourced (full texts unreachable; PRIME non-commercial licence): declared in the proposed LIMITATIONS text of the Evidence; they remain reachable only through NEO-EXTERNAL-001. Lead: add the LIMITATIONS.md entry.
2. ONCO-IMMUNOGEN-001 (DAI, foreignness) should call `TcrRecognition.AnalyzeSubstitution` rather than re-implement the TCR-facing score (dedup).
3. MCP tool (U7): `neo_tcr_immunogenicity_score` (peptide, optional allele or masked positions) and `neo_tcr_substitution_analysis`, server Oncology (B34), delegating one-to-one.
