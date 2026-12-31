# Test Specification: DISORDER-PRED-001

**Test Unit ID:** DISORDER-PRED-001
**Area:** ProteinPred
**Algorithm:** Disorder Prediction
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-30

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | URL | Accessed |
|---|--------|---------------|-----|----------|
| 1 | Campen et al. (2008) TOP-IDP Scale | 1 | https://pmc.ncbi.nlm.nih.gov/articles/PMC2676888/ | 2026-02-11 |
| 2 | Wikipedia — Intrinsically disordered proteins | 3 | https://en.wikipedia.org/wiki/Intrinsically_disordered_proteins | 2026-02-10 |
| 3 | Wikipedia — Hydrophilicity plot (Kyte-Doolittle) | 3 | https://en.wikipedia.org/wiki/Hydrophilicity_plot | 2026-02-10 |
| 4 | Wikipedia — Amino acid | 3 | https://en.wikipedia.org/wiki/Amino_acid | 2026-02-10 |
| 5 | Kyte & Doolittle (1982) | 1 | doi:10.1016/0022-2836(82)90515-0 | — |
| 6 | Dunker et al. (2001) | 1 | PMID 11381529 | — |
| 7 | Uversky et al. (2000) | 1 | — | — |

### 1.2 Key Evidence Points

1. Kyte-Doolittle hydropathy scale: 20 amino acid values from -4.5 (R) to 4.5 (I) — Kyte & Doolittle (1982), Wikipedia
2. Disorder-promoting amino acids: {A, R, G, Q, S, P, E, K} (8 AA) — Dunker et al. (2001)
3. Order-promoting amino acids: {W, C, F, I, Y, V, L, N} (8 AA) — Dunker et al. (2001)
4. Ambiguous amino acids: {D, H, M, T} (4 AA) — Dunker et al. (2001)
5. TOP-IDP scale: 20 amino acid disorder propensity values — Campen et al. (2008), Table 2, PMC2676888
6. IDPs distinguished by low mean hydropathy + high mean net charge — Uversky et al. (2000)
7. Charge at pH 7: R=+1, K=+1, H≈+0.1, D=-1, E=-1, others=0 — Wikipedia Amino acid
8. Proline and Glycine promote conformational flexibility and disorder — Wikipedia Amino acid

### 1.3 Documented Corner Cases

1. Sequences shorter than window size have boundary effects — Kyte & Doolittle (1982) window method
2. Unknown amino acids not in standard 20 — no authoritative guidance; implementation ignores them

### 1.4 Known Failure Modes / Pitfalls

1. Window boundary effects at sequence termini reduce prediction accuracy — inherent to sliding window methods

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `PredictDisorder(sequence, windowSize, threshold)` | DisorderPredictor | **Canonical** | Main prediction entry point |
| `CalculateDisorderScore(window)` | DisorderPredictor | **Internal** | Private; tested indirectly via PredictDisorder |
| `GetDisorderPropensity(char)` | DisorderPredictor | **Moved** | Owned by DISORDER-PROPENSITY-001 (Method Index); tests live there |
| `IsDisorderPromoting(char)` | DisorderPredictor | **Moved** | Owned by DISORDER-PROPENSITY-001 |
| `DisorderPromotingAminoAcids` | DisorderPredictor | **Moved** | Owned by DISORDER-PROPENSITY-001 |
| `OrderPromotingAminoAcids` | DisorderPredictor | **Moved** | Owned by DISORDER-PROPENSITY-001 |
| `AmbiguousAminoAcids` | DisorderPredictor | **Moved** | Owned by DISORDER-PROPENSITY-001 |
| `CalculateHydropathy(string)` | DisorderPredictor | **Delegate** | Mean Kyte-Doolittle hydropathy (GRAVY); delegates to canonical `SequenceStatistics.CalculateHydrophobicity` (2026-09 dedup) |

> **2026-06-14 (DISORDER-PROPENSITY-001):** the five amino-acid propensity/classification
> methods above were over-claimed by this spec; per the Method Index in `ALGORITHMS_CHECKLIST_V2.md`
> `GetDisorderPropensity`, `IsDisorderPromoting`, `DisorderPromotingAminoAcids`, and
> `OrderPromotingAminoAcids` belong to DISORDER-PROPENSITY-001. Their tests (and the
> `AmbiguousAminoAcids` / disjointness tests that complete the classification) were moved to
> `DisorderPredictor_GetDisorderPropensity_Tests.cs`. PredictDisorder normalized-score tests
> (which exercise the scale) remain here.

**Note:** All previously missing methods have been implemented. Scoring uses pure TOP-IDP averaging with published cutoff 0.542.

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | ResiduePredictions.Count == sequence.Length | Yes | Mathematical identity |
| INV-2 | All DisorderScore values ∈ [0, 1] | Yes | Normalized TOP-IDP averaging (inherently [0,1]) |
| INV-3 | OverallDisorderContent ∈ [0, 1] | Yes | Fraction definition |
| INV-4 | MeanDisorderScore ∈ [0, 1] | Yes | Average of normalized values ∈ [0, 1] |
| INV-5 | Case invariance: upper == lower results | Yes | Implementation `SequenceCase.ToUpperAscii` (ASCII-only, U+017F is not `S`) |
| INV-6 | DisorderPromoting ∪ OrderPromoting ∪ Ambiguous = all 20 AA | Yes | Dunker et al. (2001): 8+8+4=20 |
| INV-7 | Empty sequence → empty result (no predictions, no regions) | Yes | Standard edge case |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | PredictDisorder_EmptySequence_ReturnsEmptyResult | Empty string → zeroed result | Sequence="", no predictions, no regions, content=0, mean=0 | Standard edge case |
| M2 | PredictDisorder_ReturnsCorrectLength | Prediction count matches input length | ResiduePredictions.Count == 20 for "ACDEFGHIKLMNPQRSTVWY" | INV-1 |
| M3 | PredictDisorder_AllScoresInRange | All scores in [0,1] | Every ResiduePrediction.DisorderScore ∈ [0, 1] | INV-2, normalized TOP-IDP averaging |
| M4 | PredictDisorder_HydrophobicSequence_LowDisorder | Poly-Ile (hydropathy 4.5, TOP-IDP -0.486) → all ordered | OverallDisorderContent == 0.0 | Uversky (2000), Campen (2008): normalized 0.2127 < 0.542 |
| M5 | PredictDisorder_ChargedPolarSequence_HighDisorder | Poly-Glu (TOP-IDP 0.736, charge -1) → all disordered | OverallDisorderContent == 1.0 | Uversky (2000), Campen (2008): normalized 0.8660 ≥ 0.542 |
| M6 | PredictDisorder_ProlineRich_HighDisorder | Poly-Pro (highest TOP-IDP 0.987) → all disordered | OverallDisorderContent == 1.0, DisorderedRegions not empty | Campen et al. (2008): normalized 1.0 ≥ 0.542 |
| M7 | PredictDisorder_CaseInsensitive | Upper vs lower case produce same results | MeanDisorderScore equal within tolerance | INV-5 |
| M8 | GetDisorderPropensity_AllTwentyAminoAcids_MatchScale | All 20 values match TOP-IDP scale | Exact values verified | Campen et al. (2008) Table 2 |
| M8b | PredictDisorder_HomopolymericSequences_MatchExactNormalizedTopIdpScores | Exact normalized TOP-IDP score for poly-W/P/E/I | W→0.0, P→1.0, E→0.8660, I→0.2127 | Campen et al. (2008): S=(TOP-IDP+0.884)/1.871 |
| M9 | IsDisorderPromoting_DisorderPromotingResidues_ReturnsTrue | A, R, Q, E, G, K, P, S → true | True for each | Dunker et al. (2001) |
| M10 | IsDisorderPromoting_OrderPromotingResidues_ReturnsFalse | W, C, F, I, Y, V, L, N → false | False for each | Dunker et al. (2001) |
| M10b | IsDisorderPromoting_AmbiguousResidues_ReturnsFalse | D, H, M, T → false (ambiguous ≠ disorder-promoting) | False for each | Dunker et al. (2001) |
| M11 | DisorderPromotingAminoAcids_ContainsExpected | Contains 8 Dunker disorder-promoting AA | Contains A,E,G,K,P,Q,R,S | Dunker et al. (2001) |
| M12 | OrderPromotingAminoAcids_ContainsExpected | Contains 8 Dunker order-promoting AA | Contains C,F,I,L,N,V,W,Y | Dunker et al. (2001) |
| M13 | PredictDisorder_ResiduePredictionsHaveCorrectPositions | Position[i] == i and Residue[i] == sequence[i] | Verified for all positions | Mathematical identity |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | PredictDisorder_SingleResidue_Handles | Single Pro input → exact score | 1 prediction, score == 1.0 (normalized TOP-IDP for P) | Boundary condition, Campen (2008) |
| S2 | PredictDisorder_ShortSequence_Handles | Sequence shorter than window | Correct count, no crash | Boundary condition |
| S3 | PredictDisorder_UnknownResidue_Handles | "XXXXX" → all scores 0.0 | 5 predictions, all scores == 0.0 | Unknown AA tolerance |
| S4 | PredictDisorder_MeanDisorderScore_IsAverage | Mean equals average of all residue scores | Computed manually | INV-4 |
| S5 | PredictDisorder_OverallDisorderContent_IsFraction | Content = disordered count / length | Verified against predictions | INV-3 |
| S6 | GetDisorderPropensity_UnknownResidue_ReturnsZero | Unknown char returns 0.0 | 0.0 | Implementation GetValueOrDefault |
| S7 | PredictDisorder_LowercaseInput_HandledCorrectly | "ppppeeee" same as "PPPPEEEE" | Same scores | Case handling |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | PredictDisorder_MixedOrderedDisordered_FindsTransition | Ordered flanks + disordered middle | MeanDisorderScore > 0, at least one region detected | Functional verification |
| C2 | PredictDisorder_CustomWindowSize_Respected | Window size parameter works | Same count, different per-residue scores on mixed P/I | Parameter verification |
| C3 | AmbiguousAminoAcids_ContainsExpected | Contains {D, H, M, T} | 4 AA — Dunker (2001) | Classification completeness |
| C4 | CalculateHydropathy_ReturnsCorrectValues | Mean Kyte-Doolittle hydropathy | Verified against known values | Kyte & Doolittle (1982) |
| C5 | ClassificationSets_AreDisjointAndCoverAll20 | 8+8+4=20, pairwise disjoint | Verified | Dunker et al. (2001) |
| R1 | PredictDisorder_AlphaSynuclein_MatchesIndependentTopIdpReference | α-synuclein (P37840, 140 aa), defaults | score[0]=0.472134, [10]=0.542236 (dis.), [69]=0.540684 (ord.), [70]=0.527271, [120]=0.613830, [139]=0.649677; content 102/140; mean 0.576684; regions [10–43],[47–66],[94–139] | Independent Python re-implementation of Campen (2008) |
| R2 | PredictDisorder_Window7_OrderDisorderTransition_MatchesReference | I10P10E5, w=7 | 25 exact window means (0.21272 … 0.865847); first disordered index 9 | Same reference |
| R3 | PredictDisorder_NonPositiveWindow_Throws | windowSize 0/−1/−21 | ArgumentOutOfRangeException (PredictDisorder + PredictDisorderRegions) | Input contract |
| R4 | CalculateHydropathy_MatchesBiopythonGravy | α-syn / 20-AA / MKWVTFISLLLLFSSAYS | −0.402857, −0.49, 1.288889 | Biopython 1.88 ProteinAnalysis.gravy() |
| R5 | CalculateHydropathy_NonStandardResiduesSkipped_DelegatesToCanonicalGravy | "AXI"/"XXX"/null | 3.15 / 0 / 0; equals SequenceStatistics.CalculateHydrophobicity | Dedup lock |

---

## 5. Audit of Existing Tests

### 5.1 Test Files

- **Canonical:** `tests/Seqeron/Seqeron.Genomics.Tests/DisorderPredictor_DisorderPrediction_Tests.cs` (49 tests)
- **Future scope:** `tests/Seqeron/Seqeron.Genomics.Tests/DisorderPredictorTests.cs` (MoRF/LowComplexity for DISORDER-REGION-001)

### 5.2 Coverage Classification

All test cases are implemented in the canonical file `DisorderPredictor_DisorderPrediction_Tests.cs`.

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1: Empty sequence | ✅ Covered | `PredictDisorder_EmptySequence_ReturnsEmptyResult` |
| M2: Correct length | ✅ Covered | `PredictDisorder_AllTwentyAminoAcids_ReturnsCorrectLength` |
| M3: Scores in range | ✅ Covered | `PredictDisorder_AllScoresInZeroOneRange` — diverse sequences |
| M4: Hydrophobic → low disorder | ✅ Covered | Poly-Ile: OverallDisorderContent == 0.0 (all scores 0.2127 < 0.542) |
| M5: Charged → high disorder | ✅ Covered | Poly-Glu: OverallDisorderContent == 1.0 (all scores 0.8660 ≥ 0.542) |
| M6: Proline-rich → all disordered | ✅ Covered | OverallDisorderContent == 1.0 + DisorderedRegions not empty |
| M7: Case insensitive | ✅ Covered | `PredictDisorder_CaseInsensitive_SameResults` |
| M8: All 20 propensity values | ✅ Covered | `GetDisorderPropensity_AllTwentyAminoAcids_MatchScale` — all 20 exact values |
| M8b: Exact normalized scores | ✅ Covered | Poly-W→0.0, Poly-P→1.0, Poly-E→0.8660, Poly-I→0.2127 |
| M9: Disorder-promoting classification | ✅ Covered | All 8 AA tested: A,R,Q,E,G,K,P,S |
| M10: Order-promoting classification | ✅ Covered | All 8 AA tested: C,F,I,L,N,V,W,Y |
| M10b: Ambiguous classification | ✅ Covered | All 4 AA tested: D,H,M,T |
| M11: DisorderPromotingAminoAcids | ✅ Covered | 8 AA verified + count check |
| M12: OrderPromotingAminoAcids | ✅ Covered | 8 AA verified + count check |
| M13: Position/Residue correctness | ✅ Covered | `PredictDisorder_ResiduePredictionsHaveCorrectPositionsAndResidues` |
| S1: Single residue | ✅ Covered | Exact score 1.0 for single Pro (normalized TOP-IDP) |
| S2: Short sequence | ✅ Covered | `PredictDisorder_ShortSequence_HandledCorrectly` |
| S3: Unknown residue | ✅ Covered | All scores == 0.0 for "XXXXX" (unknown contributes nothing) |
| S4: Mean is average of scores | ✅ Covered | `PredictDisorder_MeanDisorderScore_IsAverageOfResidueScores` |
| S5: Content is fraction | ✅ Covered | `PredictDisorder_OverallDisorderContent_IsFraction` |
| S6: Unknown propensity zero | ✅ Covered | `GetDisorderPropensity_UnknownResidue_ReturnsZero` |
| S7: Lowercase input | ✅ Covered | `GetDisorderPropensity_LowercaseInput_SameAsUppercase` |
| C1-C5: COULD tests | ✅ Covered | All 5 COULD tests implemented |

### 5.3 Canonical Test Files

| File | Role | Test Count |
|------|------|------------|
| `DisorderPredictor_DisorderPrediction_Tests.cs` | DISORDER-PRED-001 canonical | 49 |
| `DisorderPredictorTests.cs` | DISORDER-REGION-001 (future) | ~12 |

---

## 6. Assumption Register

**Total assumptions:** 0

All parameters sourced from published peer-reviewed research. No implementation-specific assumptions remain.

---

## 7. Notes

Three classification sets (disorder/order/ambiguous) cover all 20 AA exactly — verified in C5.

---

## Audit R3-A10 addition: metapredict BiLSTM (`DisorderPredictor_Metapredict_Tests.cs`, 51 tests; MCP 2)

Method: `PredictMetapredict(sequence, MetapredictNetwork, normalized)`; networks loaded by `MetapredictNetwork.Load / LoadFromPath` from the caller's metapredict files (not bundled, see Evidence).

| ID | Test | Reference value |
|---|---|---|
| P1 | `RawOutputs_MatchTorchReference` x 18 (V1/V2/V3 x p53 TAD, alpha-synuclein, ubiquitin, poly-E, `GSAK`, mixed-case) | unmodified metapredict 3.1.1 `architectures.py` + `encode_sequence.one_hot` (torch 2.16 CPU) on synthetic seeded networks of the real architectures, tolerance 1e-6 |
| P2 | `NormalizedOutputs_AreClippedToUnitInterval` x 18; the oracle contains values < 0 and > 1 | `np.clip(out, 0, 1)` of `predictor.py` |
| P3 | V1 file in the legacy (pre-1.6) pickle container, V2 in a zip state dict, V3 in a pytorch-lightning-style checkpoint (optimizer state, loop counters, floats, hyper-parameters ignored) all load; architecture read from tensor shapes (5x1, 10x2, 12x2 + LayerNorm); default thresholds 0.42 / 0.5 / 0.5 | `network_parameters.py`, `parameters.py` |
| P4 | lowercase = uppercase; single residue; empty/null, non-standard residue (`X`, `*`, `B`) -> `ArgumentException` (reference `ValueError`); V3 file as V2 and vice versa, garbage file -> `FormatException`; directory lookup of the PyPI file names | `encode_sequence.one_hot` |
| P5 | MCP `predict_disorder_metapredict`: all 18 oracle rows via the tool (version string case-insensitive), raw mode, missing/bad path, unknown version, `SEQERON_METAPREDICT_DATA` | same oracle |

Real V1/V2/V3 files of the PyPI sdist (not committed): max |diff| 2.5e-7 over 18 sequence/version pairs (Evidence).

---

## Audit R4-A7 addition: metapredict domains and pLDDT (`DisorderPredictor_MetapredictDomains_Tests.cs`, 278 tests; MCP 5 + contract examples)

Methods: `PredictDisorderDomains(scores, ...)` (= `get_domains` / `predict_disorder_domains_from_external_scores`), `PredictMetapredictDomains(sequence, network, ...)` (= `predict_disorder_domains`), `PredictPlddt(sequence, network, ...)` (= `predict_pLDDT`); pLDDT networks by `MetapredictNetwork.LoadFromPath / Load(.., PlddtVersion)`. Evidence section "Domain decomposition and pLDDT".

| ID | Test | Reference value |
|---|---|---|
| D1 | `ScoreProfile_MatchesMetapredictGetDomains` x 160 (20 profiles x 8 parameter sets: smoothed score 1e-12, IDR and folded boundaries exact) | unmodified metapredict 3.1.1 `domain_definition.get_domains`, pure-Python and Cython identical (`gen_domains_oracle.py`) |
| D2 | `ScoreOracle_ExercisesEveryBranch` (no-IDR, no-folded, multi-IDR, short-input and override outcomes all present), `DomainsAreComplementary_AndCoverTheSequence` x 160 | same oracle; `get_domains` docstring ("fully complementary") |
| D3 | short input (n < 3 x gap + 1): one IDR iff the binarised mean reaches the threshold; single residue; smoothed score clipped to [0, 1] | `__build_domains_from_values` |
| D4 | `Network_DomainsMatchPredictDisorderDomains` x 30 (V1/V2/V3 x the 5 records of `data/test_data.fasta` x threshold network-default and 0.25: boundaries exact, scores on the 4-decimal float32 grid), `Network_ScoresAreMostlyExactOnTheFourDecimalGrid` (> 99.9% equal), default threshold = the network's | unmodified `predict()` (float32, clip, `np.round(., 4)`) + `get_domains` on synthetic networks |
| D5 | argument validation: null / empty scores, NaN / infinite score or threshold, threshold outside [0, 1], negative sizes, pLDDT network passed to the disorder API, invalid residue | `meta_tools.valid_range`, `one_hot` |
| L1 | `Plddt_MatchesPredictPlddt` x 70 (V1/V2 x 5 sequences x 7 modes: default, decimals, disorder score default / custom base+top, unnormalized, unrounded, unnormalized unrounded) incl. both clips (values < 0 and > 100, disorder score 0 and 1) | unmodified `predict_pLDDT` on synthetic pLDDT networks (`gen_plddt_oracle.py`): unrounded 2e-4 (float32 x 100), 4-decimal rounded one step |
| L2 | generation multipliers (V1 x1 / 0.01, V2 x100 / 1), disorder score = `1 - (p - 0.35) / 0.6`, rounding lies on the float32 4-decimal grid, validation (empty, invalid residue, null / disorder network, `plddtTop <= plddtBase`, NaN base) | `predictor.py` |
| L3 | architecture read from the file (6 x 2 V1, 9 x 1 + LayerNorm V2), V2 file as V1 and vice versa -> `FormatException`, default file names, install-layout directory search (`metapredict/backend/ppLDDT/networks`), a pLDDT network has no `DefaultThreshold` | `network_parameters.py` |
| M1 | MCP `predict_disorder_domains`: all 160 score rows through the tool, all 30 network rows, errors (neither / both inputs, bad version / path / residue, override in sequence mode); `predict_plddt`: all 70 oracle rows through the tool with scale labels, errors, `SEQERON_METAPREDICT_DATA`; registration contract; stdio contract examples | same oracles |

Real V1/V2/V3 disorder files and V1/V2 pLDDT files of the PyPI sdist (not committed): domains identical on 15/15, pLDDT max |diff| 1.9e-5 unrounded, 47/4270 rounded values one step apart (Evidence).


### R5-A6 / R5-A10 additions (F179-F181)

| ID | Test | Reference value |
|---|---|---|
| FI1 | `DisorderPredictor_FoldIndex_Tests`: `SherloccRounding_ReproducesTheFoldIndexBlockOfSherloccPl` x 45 (9 sequences x windows 51 / 21 / 20 / 5 / 1, 1e-12, `na` edges), `Unrounded_StaysWithin...` x 45 (0.0035), closed forms (poly-E, poly-I), window placement (even window), `minimumUnfoldedLength`, guards | `foldindex_sherlocc_oracle.tsv` = unmodified sherlocc.pl FoldIndex block (perl 5.38) |
| IU1 | `DisorderPredictor_IsUnstruct_Tests`: `MatchesTheCompiledReference` x 33 (11 sequences x pattern options 0/1/2, plp 1e-12, pattern flags exact), oracle exercises patterns and both states, guards / normalisation | `isunstruct_oracle.tsv` = `pred_del.cpp` of IsUnstruct 2.02 compiled from source |
| RN1 | `DisorderPredictor_Ronn_Tests` (R5-A6b): `MatchesTheBioJavaReference` x 27 (9 sequences x priors 0.53 / 0.5 / 0.7, scores 2e-6, per-residue call), `BuiltInTables_EqualTheJavaConstants` (INDEX, the 400-cell table, the 10 thresholds), `RonnMatrix_IsNotTheCanonicalBlosum62` (38 / 26), minimum length 20, regions = runs of the calls, case / whitespace / B,J,O,U,X as alanine, guards | `ronn_oracle.tsv` = BioJava `ORonnModel` compiled with javac and run as `ORonn.call()` |
| DM1 | `DisorderPredictor_DynaMine_Tests` (R5-A6b): `MatchesTheBio2ByteReference` x 90 (15 sequences x 6 types, 1e-12), the oracle covers windows 5 / 7 / 11 / 17 / 19 / 25 / 51 and the 4-residue case, `AutomaticWindow` x 13, model table windows, forced window, case / whitespace / unknown = X, `PredictAll`, guards | `dynamine_oracle.tsv` = `DynaMine.predictSeqs` of the unmodified b2bTools 3.0.9 wheel |
| MB1 | `DisorderPredictor_MetapredictBatch_Tests`: `PredictAll_...` x 8 (5 networks, 1.1e-4), `PercentDisorder_...` x 108 (1e-9, both modes, thresholds default / 0.3 / 0.7), FASTA x 20 (V1-V3 disorder, V1-V2 pLDDT, sequences exact), the six `InvalidSequenceAction` values and protfasta errors | `metapredict_synth_{all,percent,fasta}_oracle.tsv` = unmodified `metapredict.meta` on the synthetic networks; protfasta 0.1.28 |
| MM2 | MCP `DisorderDynaMineRonnMcpTests` (5): `predict_dynamine` all six types against `dynamine_oracle.tsv`, single type / forced window, errors; `predict_ronn` against `ronn_oracle.tsv`, regions, prior, errors; contract tests list both tools |
| MM1 | MCP `DisorderMetapredictBatchMcpTests` (8): `predict_foldindex`, `predict_isunstruct`, `predict_metapredict_all`, `percent_disorder`, `predict_disorder_metapredict_fasta`, `predict_plddt_fasta` against the same oracle rows, error mapping (`FormatException` -> `ArgumentException`); contract tests list the six tools |


### R6-A7 additions: EFoldMine, PSIPRED single sequence, DisoMine, DISOPRED 3.1 (F240-F246)

| ID | Test | Reference value |
|---|---|---|
| PS1 | `DisorderPredictor_Psipred_Tests` (12 + 1 env-gated): synthetic-network rows (exact: states and the three-decimal C / H / E of pass 1 and pass 2; three `psipass2` parameter variants), real-weights rows (`SEQERON_PSIPRED_DATA`), oracle coverage (5-residue minimum, B / Z / U / J letters, all three states), case / whitespace, value format, invalid sequences, 10000 residues, weight-file errors (missing, truncated, oversized, non-numeric) | `psipred_oracle.tsv` = `seq2mtx`, `psipred`, `psipass2` compiled from the PSIPRED 4.1 source (20 rows) |
| EF1 | `DisorderPredictor_DisoMine_Tests` EFoldMine rows x 6 (1e-9: 7, 12, 25, 60, 120, 300 residues; lower case; the numpy / Python rounding rule is exercised by e120), guards (7-residue minimum), threshold constant | `disomine_oracle.tsv` = unmodified b2bTools 3.0.9 `EFoldMine.predictSeqs` |
| DM1b | `DisorderPredictor_DisoMine_Tests` DisoMine rows (5 sequences of 20-250 residues x synthetic / real PSIPRED, 5e-6), `PsipredResult` overload equals the networks overload, probability range, case / whitespace, PSIPRED input sensitivity, guards | `disomine_oracle.tsv` = unmodified wheel Python, PSIPRED programs from source |
| DP1 | `DisorderPredictor_Disopred3_Tests` (25 + 1 env-gated): five profiles through the pipeline against the five output files of the programs column by column (DISOPRED2 raw / smoothed / call, network, nearest neighbour, combined score / call, protein-binding state / score), rates 1 / 10, real trained data (`SEQERON_DISOPRED_DATA`), oracle discrimination, `FromSequence` equals the `seq2mtx` text, protein-binding switch, determinism, guards, profile / data / library parse errors, comment tokens, wrong residue count entries dropped | `Disopred3/oracle` = `disopred2`, `diso_neu_net`, `diso_neighb`, `combine`, `svm-predict` compiled from the DISOPRED 3.1 source, driven by `run_disopred.pl` |
| DP2 | MCP `DisorderDisoMinePsipredDisopredToolTests` (8): the four tools against the same oracle rows, forwarded `iterations`, profile text, rate / protein-binding switches, errors, environment variables; registration and stdio contract lists with the four documented examples | same oracles |

Open assumptions: the DISOPRED nearest-neighbour library is synthetic (the real `dso_lib` was unreachable, HTTP 503); the PSIPRED binaries of the b2bTools wheel were not executed, so equality of the wheel's binaries with the repository source is not tested here; `long double` arithmetic of the DISOPRED2 step is emulated with `double` (all compared values are rounded text).

