# TCR Recognition: Position-Weighted Immunogenicity Score (Calis 2013)

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology / neoantigen immunogenicity |
| Test Unit ID | NEO-TCR-001 |
| Related Projects | Seqeron.Genomics.Oncology |
| Implementation Status | Production |
| Last Reviewed | 2026-12-23 |

Research-grade, alpha, not for clinical or diagnostic use.

## 1. Overview

For a peptide presented on an MHC class I molecule, the model of Calis et al. (2013) scores how much the residues
that face the T-cell receptor resemble those of known immunogenic peptides: each non-anchor residue contributes
its log-enrichment score multiplied by the importance of its position, and anchor positions of the HLA molecule are
masked [1]. The score is a closed-form sum (exact, deterministic) and a weak ranking feature, not a classifier
(cross-validated AUC about 0.65) [1]. The unit also exposes the per-length position-importance table and a
mutant-versus-wild-type comparison of the TCR-facing positions (gap-analysis item 51). Constants, length rule, default
mask and the 45 allele masks are those of the original IEDB Class I Immunogenicity tool 3.0 [2].

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Positions P4-P6 of a presented 9-mer are the most important for immunogenicity, and large aromatic residues are
associated with immunogenicity [1]. Anchor residues (P1, P2 and P9 for most HLA molecules; P2, P5, P9 for HLA-B*0801)
are driven by MHC binding and are masked, because their enrichment is not informative about TCR recognition [1].
Training data: 600 immunogenic and 181 non-immunogenic non-redundant 9-mer pMHCs, binding predicted below 500 nM;
3-fold cross-validation gave 66% of immunogenic versus 44% of non-immunogenic peptides with a positive score,
AUC 0.65 [1].

### 2.2 Core Model

Calis 2013, Suppl. Table S1, formula (1) [1]:

```
S(H, L) = sum_{p=1..L} E[aa(L,p)] x I[p] x M(H,p)         M(H,p) = 0 at anchor positions of H, else 1
```

E (natural-log enrichment, amino-acid frequency in immunogenic versus non-immunogenic non-anchor positions):
A 0.127, C -0.175, D 0.072, E 0.325, F 0.380, G 0.110, H 0.105, I 0.432, K -0.700, L -0.036, M -0.570, N -0.021,
P -0.036, Q -0.376, R 0.168, S -0.537, T 0.126, V 0.134, W 0.719, Y -0.012 [1][2].
I (Kullback-Leibler importance, 9-mer): P1 NA, P2 NA, P3 0.10, P4 0.31, P5 0.30, P6 0.29, P7 0.26, P8 0.18, P9 NA
(NA = 0 here) [1][2]. Worked example: SLFNTVATL with HLA-A*02:01 (masks 1, 2, 9), S = 0.164 (paper), 0.16385 (tool) [1][2].

Length rule (IEDB tool 3.0, not in the paper) [2]: for L > 9 the weights are I[P1..P5], then (L-9) positions of 0.30,
then I[P6..P9] aligned to the C-terminus; for L < 9 the first L weights are used (N-terminus aligned). Default
mask: P1, P2, C-terminus. Allele masks are absolute positions (for a 10-mer, "9" masks P9, not the C-terminus) [2].

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | The model was fitted on 9-mers (paper selected 8-10-mers) [1]; lengths 8 and 10-14 follow the tool's weight convention [2] | Scores for L != 9 are not a published result |
| ASM-02 | Anchor positions are those of the IEDB tool (default P1, P2, C-terminus; 45 alleles) [2] | Alleles outside the table need an explicit mask; the default mask is only a proxy |
| ASM-03 | Accepted length window 8-14 (class I presented-peptide window of `OncologyAnalyzer.IsValidPeptideLength`); not from a source | Outside the window the methods throw |
| ASM-04 | The derived mutant-versus-wild-type features (`DeltaScore`, `IsScoredPosition`) are direct arithmetic of formula (1); no threshold is published and none is shipped | None; the numbers are differences of the published score |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Replacing the residue at a masked position leaves S unchanged | M(H,p) = 0 in formula (1) |
| INV-02 | Replacing the residue at an unmasked position p by X changes S by I[p] x (E[X] - E[old]) | linearity of formula (1) |
| INV-03 | The `Contribution` values of `GetPositionContributions` sum to the score for the same mask | definition |
| INV-04 | `DeltaScore` = S(mutant) - S(wild type) = sum of `ScoreDelta` | formula (1) |
| INV-05 | I[P1] = I[P2] = I[PL] = 0 for L >= 9; the importance vector has L entries | tool length rule [2] |
| INV-06 | Input is case-insensitive | the tool upper-cases [2] |
| INV-07 | The default-masked score depends only on P3..P(L-1) | default mask and I |
| INV-08 | The allele table has 45 entries, each position in 1..9 | tool source [2] |
| INV-09 | Pure function: results are independent of call order | no state |

### 2.5 Comparison with Related Methods

| Aspect | Calis 2013 score (implemented) | Chowell 2015 / PRIME / DeepImmuno |
|--------|-------------------------------|-----------------------------------|
| Form | closed form, 20 + 9 constants | contact-residue hydrophobicity / trained models |
| Availability | CC BY paper, runnable original tool [1][2] | full text unreachable, non-commercial licence, large weights (see Evidence) |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| peptide | string | required | MHC class I peptide | letters ACDEFGHIKLMNPQRSTVWY (case-insensitive); length 8-14 |
| maskedPositions | IReadOnlyCollection&lt;int&gt; | default anchors {1, 2, L} | 1-based masked positions; replaces the default mask completely | each in 1..L |
| allele | string | none | IEDB allele key; '*' and ':' are stripped, lookup is case-sensitive | one of the 45 keys |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| score | double | S of formula (1); positive = more like immunogenic peptides; not a probability |
| TcrFacingPosition | record | Position (1-based), Residue, Importance, LogEnrichment, IsMasked, Contribution |
| TcrSubstitutionAnalysis | record | WildTypeScore, MutantScore, DeltaScore, Substitutions (Position, WildTypeResidue, MutantResidue, Importance, IsScoredPosition, ScoreDelta) |

### 3.3 Preconditions and Validation

`ArgumentNullException` for null; `ArgumentException` for an empty peptide, a character outside the 20 letters, an unknown
allele, or peptides of different length in `AnalyzeSubstitution`; `ArgumentOutOfRangeException` for a length outside 8-14 and
for a masked position outside 1..L (the tool exits with code 1 in the corresponding cases) [2]. An allele mask applied to a
peptide shorter than its largest position (an 8-mer with an anchor at 9) is rejected the same way (not covered by the tool corpus).

## 4. Algorithm

### 4.1 High-Level Steps

1. Validate and upper-case the peptide; build the weight vector for its length.
2. Build the mask (default, explicit, or allele).
3. Sum weight x log enrichment over the unmasked positions.
4. For a substitution analysis, score both peptides with the same mask and report the differing positions.

### 4.2 Reference Tables

Per-length importance (IEDB tool length rule [2]; P1 first):

| L | importance |
|---|-----------|
| 8 | 0, 0, .10, .31, .30, .29, .26, .18 |
| 9 | 0, 0, .10, .31, .30, .29, .26, .18, 0 |
| 10 | 0, 0, .10, .31, .30, .30, .29, .26, .18, 0 |
| 11 | 0, 0, .10, .31, .30, .30, .30, .29, .26, .18, 0 |
| 12 | 0, 0, .10, .31, .30, .30, .30, .30, .29, .26, .18, 0 |

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| score, contributions, substitution analysis | O(L) | O(L) | L <= 14 |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [TcrRecognition.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/TcrRecognition.cs)

- `TcrRecognition.CalculateImmunogenicityScore(peptide[, maskedPositions | allele])`: formula (1).
- `TcrRecognition.GetPositionImportance`, `GetDefaultAnchorPositions`, `AlleleAnchorPositions`, `TryGetAlleleAnchorPositions`: tables.
- `TcrRecognition.GetPositionContributions`, `AnalyzeSubstitution`: itemised score and mutant-versus-wild-type comparison.

### 5.2 Current Behavior

All published collections are read-only. The class carries no state.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Formula (1), the 20 E values, the 9 importance values, the default mask, the 45 allele masks and the length rule of the IEDB tool 3.0; reproduced against 760 oracle rows of the unmodified tool within the 5-decimal print rounding (the 15-mer default rows are outside the library window).

**Intentionally simplified:**

- Length window 8-14: **consequence:** longer peptides throw although the tool accepts any length (ASM-03).

**Not implemented:**

- Chowell 2015 TCR-contact hydrophobicity; **users should rely on:** no current alternative (full text unreachable).
- PRIME (non-commercial licence, needs MixMHCpred), DeepImmuno / BigMHC (trained weights); **users should rely on:** external scores supplied by the caller (NEO-EXTERNAL-001).
- Structure-based TCR-pMHC docking; **users should rely on:** external tools.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Lengths other than 9 | Assumption | tool convention, not a published result | accepted | ASM-01 |
| 2 | P7 significance: table `*` (p < 0.05), text p = 0.06 [1] | Assumption | none; the weight 0.26 is unaffected | accepted | recorded as a source disagreement |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| lower-case peptide | accepted, upper-cased | tool [2] |
| 10-mer with allele mask {2,3,9} | masks absolute P9; P10 has weight 0 | tool convention [2] |
| 8-mer, default mask | P8 (weight .18) is the C-terminus and unused | default mask [2] |
| 8-mer, explicit mask {1,2} | P8 is scored | formula (1) |
| mutation at a masked or zero-weight position | `IsScoredPosition` false, delta 0 | M(H,p) = 0 |
| identical peptides | no substitutions, delta 0 | definition |

### 6.2 Limitations

Fitted on 9-mer, mostly mouse/HLA-transgenic data; AUC about 0.65, so the score is a weak ranking feature and never a
decision rule; the magnitude is not a probability [1]. Lengths other than 9 use the tool's convention. The default mask is a
proxy for alleles outside the 45-entry table. Proposed text for `docs/Validation/LIMITATIONS.md` (to be added by the lead):

> **NEO-TCR-001 (TCR-recognition features).** Implemented: the Calis 2013 class I immunogenicity score (log-enrichment x position importance, anchor masking), exactly as in the IEDB Class I Immunogenicity tool 3.0. The model was fitted on 9-mer MHC-I peptides (600 immunogenic, 181 non-immunogenic, mouse/HLA-transgenic data); cross-validated AUC is about 0.65, so the score is a weak ranking feature and never a decision rule. Peptide lengths other than 9 use the IEDB tool's length convention (extra central positions weighted 0.30; 8-mers N-terminus aligned), which is not a published result. Not implemented because not obtainable or not redistributable: Chowell 2015 TCR-contact hydrophobicity models (full text unreachable), PRIME (non-commercial licence, depends on MixMHCpred), DeepImmuno / BigMHC networks (large trained weights; external predictors are reachable through NEO-EXTERNAL-001), structure-based TCR-pMHC docking. Research-grade, alpha, not for clinical or diagnostic use.

## 7. Examples and Related Material

### 7.1 Worked Example

```csharp
double s = TcrRecognition.CalculateImmunogenicityScore("SLFNTVATL", "HLA-A*02:01");   // 0.16385
var a = TcrRecognition.AnalyzeSubstitution("SLFNTVATL", "SLFATVATL", "HLA-A*02:01");  // P4 N->A, DeltaScore = 0.31 x (0.127 + 0.021) = 0.04588
```

SLFNTVATL, masks 1, 2, 9: 0.10 x 0.380 + 0.31 x (-0.021) + 0.30 x 0.126 + 0.29 x 0.134 + 0.26 x 0.127 + 0.18 x 0.126 = 0.16385 [1].

### 7.3 Related Tests, Evidence, or Documents

- Tests: [TcrPmhcRecognition_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/TcrPmhcRecognition_Tests.cs) covers INV-01 to INV-09
- Evidence: [NEO-TCR-001-Evidence.md](../../Evidence/NEO-TCR-001-Evidence.md)
- Related algorithms: [Neoantigen_Peptide_Generation](Neoantigen_Peptide_Generation.md), [MHC_Peptide_Binding_Classification](MHC_Peptide_Binding_Classification.md)

## 8. References

1. Calis JJA, Maybeno M, Greenbaum JA, Weiskopf D, De Silva AD, Sette A, Kesmir C, Peters B. 2013. Properties of MHC class I presented peptides that enhance immunogenicity. PLoS Comput Biol 9(10):e1003266. https://doi.org/10.1371/journal.pcbi.1003266
2. IEDB Class I Immunogenicity tool 3.0 (reference implementation). https://downloads.iedb.org/tools/immunogenicity/3.0/IEDB_Immunogenicity-3.0.tar.gz ; https://tools.iedb.org/immunogenicity/
