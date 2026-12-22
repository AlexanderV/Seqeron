# Test Specification: MIRNA-PRECURSOR-001

**Test Unit ID:** MIRNA-PRECURSOR-001
**Area:** MiRNA
**Algorithm:** Pre-miRNA Hairpin Detection
**Status:** ☑ Validated — B13 re-review (2026-11-25 – 2026-12-22): Stage A PASS-WITH-NOTES / Stage B FAIL→FIXED (F8–F10, F40, F46, F51, F53); MFE-fold opt-in added 2026-06-24, MFE fold is the default since F40
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-11-25 (B13 review: F8–F10)

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | URL | Accessed |
|---|--------|---------------|-----|----------|
| 1 | Bartel (2004), Cell 116:281-297 | 1 | doi:10.1016/S0092-8674(04)00045-5 | 2026-02-10 |
| 2 | Ambros et al. (2003), RNA 9:277-279 | 1 | doi:10.1261/rna.2183803 | 2026-02-10 |
| 3 | Bartel (2009), Cell 136:215-233 | 1 | doi:10.1016/j.cell.2009.01.002 | 2026-02-10 |
| 4 | Krol et al. (2004), J Biol Chem 279:42230-42239 | 1 | doi:10.1074/jbc.M404931200 | 2026-02-10 |
| 5 | Wikipedia: MicroRNA | 4 | https://en.wikipedia.org/wiki/MicroRNA | 2026-02-10 |
| 6 | miRBase (Griffiths-Jones, 2006) | 5 | https://mirbase.org/ | 2026-02-10 |
| 7 | Bonnet et al. (2004), Bioinformatics 20(17):2911 | 1 | doi:10.1093/bioinformatics/bth374 | 2026-06-24 |
| 8 | Zhang et al. (2006), Cell Mol Life Sci 63:246 (AMFE/MFEI) | 1 | Cell Mol Life Sci 63:246-254 | 2026-06-24 |
| 9 | Meyers/Bartel et al. (2008), Plant Cell 20:3186 | 1 | doi:10.1105/tpc.108.064311 (PMC2630443) | 2026-06-24 |
| 10 | Han et al. (2006), Cell 125:887-901 (Drosha ~11 bp ruler) | 1 | doi:10.1016/j.cell.2006.03.043 (PMID 16751099) | 2026-06-24 |
| 11 | Park et al. (2011), Nature 475:201-205 (Dicer 5' counting ~22 nt) | 1 | doi:10.1038/nature10198 (PMID 21753850) | 2026-06-24 |
| 12 | Auyeung et al. (2013), Cell 152:844-858 (UG/UGU/CNNC motifs) | 1 | doi:10.1016/j.cell.2013.01.031 (PMID 23415231) | 2026-06-24 |
| 13 | miRBase hsa-mir-21 (MI0000077; mature MIMAT0000076) | 5 | https://mirbase.org/hairpin/MI0000077 | 2026-06-24 |

### 1.2 Key Evidence Points

1. Pre-miRNAs are ~60–120 nt hairpin structures — Bartel (2004)
2. Stem length: the consecutive-pairing screen uses ≥18 bp as an **operational screen parameter, not a published criterion** (Krol 2004 states no 18-bp threshold; the published criterion is ≥16 bp, Ambros 2003, used by the default MFE mode)
3. Terminal loop size typically 3–15 nt (up to 25 nt in some cases) — Bartel (2004)
4. Mature miRNA is ~22 nt, from one arm of the hairpin — Bartel (2009)
5. Star (passenger) strand from opposite arm — Wikipedia/MicroRNA (citing Bartel 2004)
6. G:U wobble pairs are valid base pairs in RNA stems — Krol (2004)
7. Dot-bracket notation: '(' for 5' stem bases, ')' for 3' stem bases, '.' for loop — standard RNA notation

**MFE-structure-based (opt-in) evidence:**

8. Pre-miRNA precursors fold to a free energy considerably lower (more stable) than shuffled sequences, unlike tRNA/rRNA — Bonnet et al. (2004).
9. AMFE = 100·MFE/length; MFEI = AMFE/(G+C)% — Zhang et al. (2006).
10. Pre-miRNA MFEI is typically > 0.85, remarkably higher than other RNAs — Zhang et al. (2006). Default acceptance cutoff `minMfei = 0.85`.
11. The mature miRNA sits in one arm of a fold-back hairpin with ≥16 complementary bases to the opposite arm — Ambros et al. (2003); single-arm duplex with ≤4 mismatches / minimal bulges — Meyers/Bartel (2008). ⇒ acceptance requires a single dominant hairpin with stem bp ≥ 16.

**Drosha/Dicer cleavage-site (opt-in) evidence:**

12. **Drosha basal ruler:** "The cleavage site is determined mainly by the distance (approximately 11 bp) from the stem-ssRNA junction" — Han et al. (2006). ⇒ Drosha 5' cut = basal junction + 11 bp (`DroshaCutBpFromBasalJunction = 11`).
13. **Dicer 5' counting rule:** "the cleavage site determined mainly by the distance (∼22 nucleotides) from the 5' end (5' counting rule)" — Park et al. (2011). ⇒ mature length fixed at ~22 nt (`DicerCutNtFrom5PrimeEnd = 22`).
14. **2-nt 3' overhang:** "Cleavage by RNase III domains results in 2-nt 3'-overhang end" — Lee et al. (2003)/Han et al. (2006). ⇒ both Drosha and Dicer leave a 2-nt 3' overhang (`RNaseIII3PrimeOverhang = 2`).
15. **CNNC motif:** enriched at positions +16..+18 downstream of the **3p** Drosha cut — Auyeung et al. (2013) (B13 F29: previously measured from the 5p cut). ⇒ optional confidence flag only (`HasCnncMotif`); basal UG at −14/−13 (`HasBasalUgMotif`).
16. **miRBase cross-check:** hsa-miR-21-5p (MIMAT0000076) = `UAGCUUAUCAGACUGAUGUUGA` (22 nt). With an 11-nt lower stem prepended so the +11 ruler lands at the 5p start, the predicted 5p mature equals this exactly.

### 1.3 Documented Corner Cases

1. **Sequence too short:** Input < minHairpinLength → no candidates possible.
2. **No complementarity:** Random sequence with no self-complementary regions → no hairpin found.
3. **Loop too small/large:** Loop < 3 or > 25 nt → rejected.
4. **Stem too short:** screen mode: < 18 consecutive base pairs → rejected; default MFE mode: < 16 base pairs in the MFE structure → rejected.
7. **Invalid lengths (B13 F10):** `minHairpinLength < 1` or `matureLength < 1` → eager `ArgumentOutOfRangeException`; `minHairpinLength` below 55 is honoured (no hidden 55-nt floor).
5. **DNA input:** T must be converted to U before analysis.
6. **Empty/null input:** Must return empty, not throw.

### 1.4 Known Failure Modes / Pitfalls

1. **Simplified consecutive-pairing model (screen mode, `useConsecutiveScreen: true`)** misses real pre-miRNAs with internal bulges; the DEFAULT (F40) folds each window (MFE) and detects them. Cost: all window energies from one banded fill (`CalculateWindowMfe`), structures traced only for windows passing the MFEI screen — 150 nt / 3 000 windows ≈ 0.8 s (was ≈ 5.7 s with one fold per window under PLINQ); the result is identical to per-window folds (FU-1 equivalence tests).
2. **Overlapping candidates** — scanning may yield multiple overlapping hairpins from same region.

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `FindPreMiRnaHairpins(sequence, minHairpinLength, maxHairpinLength, matureLength, useConsecutiveScreen=false, minMfei=0.85)` | MiRnaAnalyzer | Canonical | Public API for pre-miRNA detection: default = MFE fold of every window via one banded fill (F40/FU-1; mature/star by Dicer 2-nt-overhang find_star); `useConsecutiveScreen: true` = consecutive-pairing screen |
| `AnalyzeHairpin(sequence, matureLength)` | MiRnaAnalyzer | Internal | Private helper, tested indirectly |
| `AssessHairpinByMfe(candidate, minMfei, minLoopSize)` | MiRnaAnalyzer | Canonical | Opt-in: assess one candidate from its real MFE structure (RNA-STRUCT-001) |
| `FindPreMiRnaHairpinsByMfe(sequence, minHairpinLength, maxHairpinLength, minMfei, minLoopSize)` | MiRnaAnalyzer | Canonical | Opt-in: window scan that folds each candidate with the MFE engine |
| `CalculateMfeIndex(freeEnergy, length, gcPercent)` | MiRnaAnalyzer | Canonical | MFEI = AMFE/(G+C)%, AMFE = 100·\|ΔG°\|/length (Zhang 2006) |
| `PredictDroshaDicerCleavage(sequence, basalJunction)` | MiRnaAnalyzer | Canonical | Opt-in: predicts Drosha (~11 bp from basal junction) + Dicer (~22 nt 5' counting) cuts, mature/star spans, 2-nt 3' overhang, optional CNNC flag (Han 2006 / Park 2011 / Auyeung 2013) |
| `ExtractPreMiRnaFeatures(sequence, minLoopSize)` | MiRnaAnalyzer | Canonical | Opt-in: published structure/sequence features (MFE, AMFE, MFEI, GC, %paired, stem bp, loop) from the real MFE structure (RNA-STRUCT-001) |
| `ClassifyPreMiRna(sequence, threshold, minLoopSize)` | MiRnaAnalyzer | Canonical | Opt-in: trained logistic-regression natural-vs-background call (miRBase positives vs di-shuffled negatives) |
| `ScorePreMiRnaFeatures(features)` | MiRnaAnalyzer | Canonical | Opt-in: bundled logistic model evaluated on a feature vector → P(natural) |
| `DinucleotideShuffle(sequence, random)` | MiRnaAnalyzer | Canonical | Opt-in: Altschul-Erickson (1985) dinucleotide-preserving shuffle — the background generator (Bonnet 2004) |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | Every returned PreMiRna has Sequence.Length ∈ [minHairpinLength, maxHairpinLength] | Yes | Definition of scanning window |
| INV-2 | Every returned PreMiRna has Start ≥ 0 and End < input.Length | Yes | Array bounds |
| INV-3 | MatureSequence.Length ≤ matureLength and > 0 | Yes | Bartel (2009): ~22 nt mature |
| INV-4 | (Screen mode, `useConsecutiveScreen: true`) StarSequence.Length == MatureSequence.Length. **Default MFE mode: the star is the miRDeep2 `find_star` product (end = partner + 2, clipped) and need not equal the mature length; invariant there: `0 < MatureSequence.Length ≤ matureLength`, mature before star on opposite arms** | Yes | Duplex symmetry (screen); Friedländer 2008 `find_star` (default, F40) |
| INV-5 | Structure.Length == Sequence.Length | Yes | Dot-bracket notation definition |
| INV-6 | Structure contains only '(', ')', and '.' characters | Yes | Standard notation |
| INV-7 | Count of '(' == Count of ')' in Structure | Yes | Balanced base pairs |
| INV-8 | FreeEnergy < 0 for all valid hairpins (stabilizing) | Yes | Turner 2004 nearest-neighbor model (NNDB) |
| INV-9 | A hairpin with a longer effective stem (27 bp / 3 nt loop since B13 F9; formerly reported as 23 bp / 11 nt) has more negative FreeEnergy than one with a shorter stem (20 bp); the added paired stem bases dominate the energy despite the differing loop size (see M11) | Yes | Turner (2004) principles |
| INV-10 | Sequence is uppercase RNA (A, U, G, C only) | Yes | T→U conversion in implementation |
| INV-11 | (MFE path) `AssessHairpinByMfe(s).FreeEnergy == RnaSecondaryStructure.CalculateMinimumFreeEnergy(s)` | Yes | MfeStructure.FreeEnergy equals scalar MFE by construction (RNA-STRUCT-001) |
| INV-12 | (MFE path) An accepted `PreMiRnaMfe` has `StemBasePairs ≥ 16`, `TerminalLoopSize ∈ [3,25]`, `Mfei ≥ minMfei` | Yes | Ambros (2003), Bartel (2004), Zhang (2006) |
| INV-13 | (MFE path) `Mfei == CalculateMfeIndex(FreeEnergy, length, GC%)` = (100·\|ΔG°\|/length)/(G+C)% | Yes | Zhang (2006) |
| INV-14..17 | (Cleavage path) superseded — see `tests/TestSpecs/MIRNA-CLEAVAGE-001.md` §3 (B13 F27–F30: 11 bp counted on the folded stem, 3p on the opposite arm via the 2-nt-overhang partner rule) | Yes | Han 2006 / Park 2011 / miRDeep2 find_star / Auyeung 2013 |
| INV-18 | (Classifier path) `DinucleotideShuffle` preserves exact dinucleotide counts, first base, last base, and length | Yes | Altschul & Erickson (1985) |
| INV-19 | (Classifier path) `ClassifyPreMiRna` returns P(natural) ∈ [0,1]; `IsNatural == (P ≥ threshold)` | Yes | Logistic model (ESL §4.4.1) |
| INV-20 | (Classifier path) `PairedFraction == 2·StemBasePairs/Length` from the MFE structure | Yes | %paired feature (microPred, Batuwita 2009) |
| INV-21 | (Classifier path) Held-out accuracy and AUC ≥ 0.90 on the fixed-seed 70/30 split | Yes | Bonnet (2004) separability |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | NullInput_ReturnsEmpty | Null sequence returns empty enumerable | Empty | Defensive coding |
| M2 | EmptyInput_ReturnsEmpty | Empty string returns empty | Empty | Defensive coding |
| M3 | ShortSequence_ReturnsEmpty | Sequence shorter than minHairpinLength | Empty | Bartel (2004): pre-miRNA ≥ ~55 nt |
| M4 | ValidHairpin_DetectsCandidate | Sequence with known stem-loop (≥18 bp stem, 5-10 nt loop, ≥55 nt total) | ≥1 PreMiRna returned | Bartel (2004), Krol (2004) |
| M5 | Position_Correct | Start/End of returned hairpin match expected position | Start/End within input | Array bounds invariant |
| M6 | MatureSequence_From5PrimeArm | Mature extracted from first matureLength bases of candidate | First N bases of hairpin | Bartel (2009): 5' arm convention |
| M7 | StarSequence_From3PrimeArm | Star extracted from last matureLength bases of candidate | Last N bases of hairpin | Bartel (2009): 3' arm |
| M8 | DotBracket_Structure_Correct | Structure has '(' for stem-5', '.' for loop, ')' for stem-3' | Matches stem/loop/stem pattern | Standard RNA notation |
| M9 | DotBracket_Balanced | Count('(') == Count(')') in structure | Equal counts | Notation definition |
| M10 | FreeEnergy_Negative | Free energy < 0 for valid hairpins | Negative value | Thermodynamic stability |
| M11 | FreeEnergy_Ordering | Longer effective stem (27 bp, F9) more negative than shorter (20 bp) | E(stem=27) = −48.48 < E(stem=20) = −36.02 | Turner (2004) nearest-neighbor model |
| M12 | StemTooShort_Rejected | 55 nt sequence with only 15 bp stem (< 18 required); tests stem rejection, not n<55 | No hairpin found | Krol (2004) |
| M13 | LoopTooLarge_Rejected | 66 nt candidate with 30 nt loop (> 25 max) | Rejected | Bartel (2004) |
| M14 | TtoU_Conversion | DNA input (with T) handled correctly | T converted to U in output | RNA biology standard |
| M15 | GU_WobblePairs_InStem | G-U pairs count as valid stem pairs | Hairpin accepted | Krol (2004) |
| M16 | SequenceLength_InRange | All returned PreMiRnas have length within [min, max] | INV-1 verified | Scanning window definition |
| M17 | Invariants_AllHold | All invariants verified on results (screen mode; the default-mode equivalents are INV-11..13 and the INV-4 note) | INV-1 through INV-10 | Multiple sources |
| M18 | Screen_RealMiRBase_HsaMir21_NotDetected_KnownLimitation | hsa-mir-21 (MI0000077, 72 nt) with `useConsecutiveScreen: true` | Empty (screen limitation) | miRBase v22 |
| M19 | Screen_RealMiRBase_HsaLet7a1_NotDetected_KnownLimitation | hsa-let-7a-1 (MI0000060, 80 nt) with `useConsecutiveScreen: true` | Empty (screen limitation) | miRBase v22 |
| F40a | FindPreMiRnaHairpins_Default_DetectsBulgedMiRBasePreMiRnas_WithViennaStructure | default mode on hsa-mir-21 [1,71] / let-7a-1 [0,79] | Vienna dot-bracket exactly; ΔG° −35.17 (Vienna −34.70, ±0.5) / −34.31 (−34.20, ±0.15) = `CalculateMinimumFreeEnergy` | ViennaRNA 2.8 `RNA.fold` |
| F40b | FindPreMiRnaHairpins_Default_MatureStar_FollowFindStarOverhangRule | mir-21 [1,71] | mature `GUCGGGUAGCUUAUCAGACUGA` (22 nt from outermost pair); star `AGUCGAUGGGCUGUCUGACA` (find_star, end = partner+2 clipped) ≠ blunt last 22 nt | miRDeep2 find_star; Park 2011 |
| F40c | FindPreMiRnaHairpins_ScreenOption_KeepsBluntLabelsAndConsecutiveStem | `ValidHairpin57`, screen mode | blunt star = last 22 nt | previous behaviour kept |
| MF1 | AssessHairpinByMfe_PerfectHairpin | `ValidHairpin57` folded by the engine: single hairpin, ΔG°=−48.48, 27 bp, loop 3, AMFE=85.052632, MFEI=1.939200; ΔG° equals `CalculateMinimumFreeEnergy` | Accepted, exact values | RNA-STRUCT-001 engine; Zhang (2006) |
| MF2 | AssessHairpinByMfe_HsaMir21_Detected | hsa-mir-21 folded: single hairpin, ΔG°=−35.13, 32 bp, loop 3, MFEI=1.003714 | **Accepted** (MFE fold detects it) | miRBase v22; RNA-STRUCT-001 |
| MF3 | AssessHairpinByMfe_HsaLet7a1_Detected | hsa-let-7a-1 (80 nt) folded: single hairpin, ΔG°=−34.31, 32 bp, loop 4, MFEI=1.009118 | **Accepted** (MFE fold detects it) | miRBase v22; RNA-STRUCT-001 |
| MF4 | HeuristicRejects_ButMfeDetects | Same hsa-mir-21: heuristic empty, MFE fold accepts | Heuristic ∅, MFE ✓ | Limitation removed |
| MF5 | AssessHairpinByMfe_NoComplementarity_Rejected | `NoComplementarity` (ΔG°=0, all dots) | Rejected (null) | Bonnet (2004) |
| MF6 | AssessHairpinByMfe_Multibranch_RejectedDespiteStrongEnergy | 5S-rRNA-like (120 nt): ΔG°=−47.04 but multibranch | Rejected on structure, not energy | Meyers/Bartel (2008) single-arm criterion |
| MF7 | FindPreMiRnaHairpinsByMfe_DesignedHairpin | Window scan over `ValidHairpin57`: yields candidate with ΔG°=−48.48, 27 bp, MFEI ≥ 0.85 | ≥1 accepted candidate | RNA-STRUCT-001 |
| MF8 | AssessHairpinByMfe_MfeiBelowThreshold_Rejected | hsa-let-7a-1 with `minMfei=1.5` (MFEI 1.009 < 1.5) | Rejected; accepted at 0.85 | Zhang (2006) cutoff |
| MF9 | CalculateMfeIndex_MatchesZhang2006 | MFEI(−48.48, 57, 25/57·100) = 1.939200; public input contract (R3-A9, F48): length ≤ 0, GC% ≤ 0 / > 100 / NaN, non-finite ΔG° ⇒ `ArgumentOutOfRangeException`; folder-derived features keep the guarded MFEI 0 for GC% = 0 (private `MfeIndexOrZero`) | Exact + validation | Zhang (2006) |
| MF10 | MfeFoldMethods_NullOrEmpty | null/empty/too-short inputs to both MFE methods | null / empty | Defensive coding |
| DD1–DD14 | PredictDroshaDicerCleavage_* | see `tests/TestSpecs/MIRNA-CLEAVAGE-001.md` (rewritten in B13 F27–F30: real pri-miRNAs + RNAfold oracle, hand-derived synthetic stems) | — | Han 2006 / Park 2011 / Auyeung 2013 |
| CL1 | ExtractPreMiRnaFeatures_HsaMir21_PinsExactStructureFeatures | hsa-mir-21: MFE=−35.13, AMFE=48.79166666666667, MFEI=1.0037142857142858, GC=0.48611111111111116, %paired=0.8888888888888888, bp=32, len=72 | Exact values | miRBase MI0000077; Zhang 2006; RNA-STRUCT-001 |
| CL2 | ExtractPreMiRnaFeatures_NullOrEmpty_ReturnsNull | null / empty | null | Defensive coding |
| CL3 | ClassifyPreMiRna_HsaMir21_IsNatural | hsa-mir-21 (real precursor) | IsNatural true; P > 0.95 | miRBase; trained model |
| CL4 | ClassifyPreMiRna_HsaLet7a1_IsNatural | hsa-let-7a-1 (real precursor) | IsNatural true; P > 0.95 | miRBase; trained model |
| CL5 | ClassifyPreMiRna_DiShuffledHsaMir21_IsBackground | di-shuffled hsa-mir-21 (seed 999) | IsNatural false; P < 0.05 | Bonnet 2004 di-shuffle negative |
| CL6 | DinucleotideShuffle_PreservesDinucleotideCountsFirstLastLength | shuffle of hsa-mir-21 | exact dinucleotide counts, first/last base, length preserved | Altschul & Erickson (1985) |
| CL7 | DinucleotideShuffle_FixedSeed_IsDeterministic | two shuffles, same seed | identical output | Reproducibility |
| CL8 | DinucleotideShuffle_Guards | null RNG / length<2 / empty | throws / unchanged / empty | Defensive coding |
| CL9 | ClassifyPreMiRna_HeldOutSplit_DiscriminatesNaturalFromBackground | fixed-seed 70/30 split of 13 positives + 4 di-shuffles each | accuracy ≥ 0.90 and AUC ≥ 0.90 on the 20 held-out examples | Bonnet 2004; held-out metric |
| CL10 | ScorePreMiRnaFeatures_RealScoresHigherThanShuffle | real vs shuffled feature vectors | P(real) > P(shuffle) | Trained model directionality |
| CL11 | ClassifyPreMiRna_Threshold_IsHonoured | threshold 0.5 vs 1.0 on hsa-mir-21 | call flips; probability unchanged | INV-19 |
| CL12 | ClassifyPreMiRna_NullOrEmpty_ReturnsNull | null / empty | null | Defensive coding |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | MultipleHairpins_LongSequence | Long sequence with two distinct hairpin regions | ≥2 candidates | Biological: miRNA clusters |
| S2 | MaxHairpinLength_Respected | Candidate exceeding maxHairpinLength filtered | Not returned | Parameter contract |
| S3 | MinHairpinLength_CustomValue | Custom minimum applied correctly | Only candidates ≥ min | Parameter contract |
| S4 | NoComplementarity_ReturnsEmpty | Random non-complementary sequence | Empty | No stem → no hairpin |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | CaseInsensitive_Input | Mixed-case input handled | Same results as uppercase | Robustness |
| C2 | MatureLength_Parameter | Custom matureLength affects MatureSequence.Length | Correct length | Parameterization |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- Original weak tests in `MiRnaAnalyzerTests.cs` lines 78–112 (#region Pre-miRNA Tests): 3 methods
- Consolidated into canonical file `MiRnaAnalyzer_PreMiRna_Tests.cs`: 25 tests

### 5.2 Coverage Classification

Rows M4-M17, S1-S4, C1-C2 and the R-F8/F9/F10 rows run the **opt-in consecutive screen** (`Screen(...)` helper, `useConsecutiveScreen: true`); the default MFE mode is covered by F40a-c, MF1-MF10 and the heavy-tier classes. "Heuristic" below means the screen.

| Test ID | Status | Notes |
|---------|--------|-------|
| M1 | ✅ Covered | Null input returns empty |
| M2 | ✅ Covered | Empty input returns empty |
| M3 | ✅ Covered | Short sequence rejected |
| M4 | ✅ Covered | Valid hairpin detected |
| M5 | ✅ Covered | Exact Start=0/End=56 + sub-window Start=1/End=55; count=2 (stems 27/26) |
| M6 | ✅ Covered | Exact mature = first 22 nt ("GCAUAGCUAGCUAGCUAGCUAG") |
| M7 | ✅ Covered | Exact star = last 22 nt ("CUAGCUAGCUAGCUAGCUAUGC") |
| M8 | ✅ Covered | Exact structure: 27×'(' + 3×'.' + 27×')' (= ViennaRNA 2.8 MFE structure; B13 F9) |
| M9 | ✅ Covered | Balanced parentheses + dot count ≥ 3 |
| M10 | ✅ Covered | Exact Turner energy −48.48 kcal/mol (NNDB hand calc = engine MFE; Vienna −48.40) (B13 F8/F9) |
| M11 | ✅ Covered | Exact energies: stem-27 = −48.48, stem-20 = −36.02 (hand-calculated; Vienna −35.80) |
| M12 | ✅ Covered | 15 bp stem rejected (stem < 18) |
| M13 | ✅ Covered | 30 nt loop rejected (> 25) |
| M14 | ✅ Covered | DNA T→U conversion verified |
| M15 | ✅ Covered | G:U wobble pairs accepted |
| M16 | ✅ Covered | Sequence length in [min, max] range |
| M17 | ✅ Covered | All 10 invariants verified in composite check |
| M18 | ✅ Covered | hsa-mir-21 not detected by the screen (detected by default, F40a) |
| M19 | ✅ Covered | hsa-let-7a-1 not detected by the screen (detected by default, F40a) |
| MF1 | ✅ Covered | Exact ΔG°=−48.48, 27 bp, loop 3, AMFE 85.052632, MFEI 1.939200; ΔG° == engine scalar MFE |
| MF2 | ✅ Covered | hsa-mir-21 ACCEPTED: ΔG°=−35.13, 32 bp, loop 3, MFEI 1.003714 |
| MF3 | ✅ Covered | hsa-let-7a-1 ACCEPTED: ΔG°=−34.31, 32 bp, loop 4, MFEI 1.009118 |
| MF4 | ✅ Covered | Heuristic ∅ vs MFE ✓ on the same real pre-miRNA |
| MF5 | ✅ Covered | No complementarity (ΔG°=0) rejected |
| MF6 | ✅ Covered | Multibranch (ΔG°=−47.04) rejected on structure |
| MF7 | ✅ Covered | Window scan yields accepted candidate |
| MF8 | ✅ Covered | minMfei gate: rejected at 1.5, accepted at 0.85 |
| MF9 | ✅ Covered | CalculateMfeIndex exact 1.939200 + input validation (F48); folder path GC%=0 ⇒ 0 |
| MF10 | ✅ Covered | null/empty/too-short handled |
| S1 | ✅ Covered | Multiple hairpins in long sequence |
| S2 | ✅ Covered | maxHairpinLength upper bound enforced |
| S3 | ✅ Covered | Custom minHairpinLength applied |
| S4 | ✅ Covered | No complementarity returns empty |
| C1 | ✅ Covered | Mixed-case input produces same results as uppercase |
| C2 | ✅ Covered | Custom matureLength=18 yields exact 18-nt mature/star |
| R-F8a | ✅ Covered (B13) | UUCG tetraloop hairpin: FreeEnergy −37.66 = NNDB stacks −41.36 + special tetraloop 3.70 (Vienna −37.60) |
| R-F8c | ✅ Covered (B13) | GA first-mismatch hairpin (57 nt): −44.80 incl. GA bonus (Vienna −44.70); former code −43.90 |
| R-F8b | ✅ Covered (B13) | ValidHairpin57 / WobbleHairpin57 / ShortHairpin47: structure == engine MFE dot-bracket, energy == NNDB hand calc == engine MFE (−48.48 / −39.80 / −38.69) |
| R-F9 | ✅ Covered (B13) | LargeHairpin110 (50-bp stem, 10-nt loop) reported with the full stem (formerly capped at 35 ⇒ rejected) |
| R-F10a | ✅ Covered (B13) | minHairpinLength = 40 honoured: ShortHairpin47 windows (0,46),(1,45),(2,44),(3,43) |
| R-F10b | ✅ Covered (B13) | matureLength < 1 / minHairpinLength < 1 ⇒ eager ArgumentOutOfRangeException (both scans); max < min ⇒ empty |
| R-GC | ✅ Covered (B13) | AssessHairpinByMfe GC% excludes non-nucleotide symbols (canonical CalculateGcFractionFast) |

**Summary:** 0 missing, 0 weak, 0 duplicate. 25 heuristic + 10 MFE-fold cases covered here; the cleavage-site cases (DD1–DD14) are specified in `tests/TestSpecs/MIRNA-CLEAVAGE-001.md`.

### 5.3 Strengthening Log (2026-03-16; historical — the M8/M10/M11 values below are the pre-F8/F9 ones: 23 bp / 11 nt, −43.50 and −36.02; re-locked by B13 F8/F9 to 27 bp / 3 nt, −48.48 and −36.02/−39.80, see 5.2)

| Test | Change | Rationale |
|------|--------|-----------|
| M5 | Permissive bounds → exact Start/End + exact candidate count | Removes ambiguity; values derived from scanning algorithm + stem pairing |
| M6 | "length ≤ 22" → exact mature sequence | "GCAUAGCUAGCUAGCUAGCUAG" derived from matureEnd=min(22,23)=22 |
| M7 | "not null" → exact star sequence | "CUAGCUAGCUAGCUAGCUAUGC" derived from starStart=57−22=35 |
| M8 | Regex pattern → exact structure string | 23×'(' + 11×'.' + 23×')' from stem=23, loop=57−46=11 |
| M10 | "< 0" → exact −4⁣⁣⁣3.50 kcal/mol | Hand-calculated from Turner 2004 NNDB: 22 stacking pairs + loop(11) + TM(CUAG) |
| M11 | Ordering only → ordering + exact magnitudes | −4⁣⁣⁣3.50 (stem-23) and −36.02 (stem-20) both hand-calculated |
| C1 | New | Mixed-case → same as uppercase (ToUpperInvariant) |
| C2 | New | matureLength=18 yields exact 18-nt mature/star |

### 5.4 Consolidation Plan

- **Canonical file:** `MiRnaAnalyzer_PreMiRna_Tests.cs` — all MIRNA-PRECURSOR-001 tests
- **Removed from existing file:** Pre-miRNA Tests region from `MiRnaAnalyzerTests.cs` (3 weak tests replaced)
- **Kept in existing file:** All other tests (reverse complement, base pairing, context, family, utility)

### 5.4b Window-scan equivalence (B13 F51, FU-1/FU-2)

`MiRnaAnalyzer_WindowScanEquivalence_Tests.cs` (Unit/Annotation; MIRNA-PRECURSOR-001, shared with MIRNA-PAIR-001): the MFE-fold window scan (`FindPreMiRnaHairpinsByMfe`, energies read from `RnaSecondaryStructure.CalculateWindowMfe`, structure traced only for windows passing the MFEI screen) equals the previous one-independent-fold-per-window implementation exactly, and `FoldMiRnaDuplex` with `RnaSecondaryStructure.CalculateLoopEnergy` equals the previous duplex loop term (no value change; B13.md F51).

### 5.5 Final State

| File | Role | Test Count |
|------|------|------------|
| `MiRnaAnalyzer_PreMiRna_Tests.cs` | Canonical for MIRNA-PRECURSOR-001 | 25 |
| `MiRnaAnalyzerTests.cs` | Residual tests for other units | Same minus 3 |

---

## 6. Design Limitations

| # | Limitation | Impact | Tests |
|---|-----------|--------|-------|
| 1 | **Screen mode (`useConsecutiveScreen: true`; the default before F40)** uses consecutive stem pairing from ends (extended up to the 3-nt minimum loop; energy/structure from the canonical RnaSecondaryStructure stem-loop since B13 F8/F9); no tolerance for internal mismatches or bulges. Real pre-miRNAs (e.g., hsa-mir-21) have asymmetric internal loops that offset pairing alignment. | Real miRBase pre-miRNAs are not detected by the **default** model. | M18, M19 |
| 2 | **Resolved (the default since F40):** `AssessHairpinByMfe` / `FindPreMiRnaHairpinsByMfe` fold the candidate with the validated Zuker–Stiegler MFE engine (RNA-STRUCT-001) and read the hairpin from the real MFE structure, detecting natural miRBase precursors. | hsa-mir-21 / hsa-let-7a-1 now detected via the MFE path. | MF2, MF3, MF4 |
| 3 | **Resolved (opt-in):** `PredictDroshaDicerCleavage` predicts the Drosha cut (~11 bp from the basal junction, Han 2006), the Dicer cut / mature length (~22 nt, 5' counting rule, Park 2011), the mature (5p) and star (3p) coordinates, the 2-nt 3' overhang, and an optional CNNC confidence flag (Auyeung 2013). Cross-checked against miRBase hsa-miR-21-5p. | Cleavage coordinates now predictable from the published rules. | DD1–DD10 |
| 4 | **Resolved (opt-in):** `ClassifyPreMiRna` is a bundled **trained** logistic-regression natural-vs-background classifier over published structure/sequence features (MFE, AMFE, MFEI, GC, %paired), trained from public-domain miRBase positives vs Altschul-Erickson di-shuffled negatives (Bonnet 2004); held-out accuracy 0.90 (18/20) and AUC 0.984375 (63/64 pairs) on the fixed-seed 70/30 split (re-trained in B13 F24 on the post-B12 features; locked by CL9, scikit-learn 1.9.1 cross-check). NO GPL miRDeep2 code was used. | Structure/sequence-feature precursor scoring now ships out of the box. | CL1–CL12 |
| 5 | **Residual:** the **read-stacking** (small-RNA-seq pileup) signal of miRDeep2 — needs the caller's sequencing reads (an alignment of reads to the locus) and is out of scope (no sequence-only algorithm can supply it). | Read-supported probabilistic scoring needs the caller's reads. | — |

---

## 7. Open Questions / Decisions

None. Behaviour is testable via the public APIs `FindPreMiRnaHairpins` (default MFE fold; `useConsecutiveScreen: true` = screen),
`FindPreMiRnaHairpinsByMfe` / `AssessHairpinByMfe` / `CalculateMfeIndex` (opt-in MFE-fold path; `CalculateMfeIndex` validates length > 0, finite ΔG°, GC% in (0,100]), exposed as MCP tools `find_pre_mirna_hairpins_by_mfe`, `assess_hairpin_by_mfe`, `calculate_mfe_index`, and
`ExtractPreMiRnaFeatures` / `ClassifyPreMiRna` / `ScorePreMiRnaFeatures` / `DinucleotideShuffle`
(opt-in trained classifier path).
