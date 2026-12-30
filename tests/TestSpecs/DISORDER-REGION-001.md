# Test Specification: DISORDER-REGION-001

**Test Unit ID:** DISORDER-REGION-001
**Area:** ProteinPred
**Algorithm:** Disordered Region Detection
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-09-28

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Campen et al. (2008) TOP-IDP Scale | 1 | https://doi.org/10.2174/092986608785849164 | 2026-02-12 |
| 2 | Dunker et al. (2001) Intrinsically disordered protein | 1 | https://doi.org/10.1016/s1093-3263(00)00138-8 | 2026-02-12 |
| 3 | van der Lee et al. (2014) Classification of IDRs | 1 | https://doi.org/10.1021/cr400525m | 2026-02-12 |
| 4 | Ward et al. (2004) Disorder prediction | 1 | https://doi.org/10.1016/j.jmb.2004.02.002 | 2026-02-12 |
| 5 | Wikipedia — Intrinsically disordered proteins | 4 | https://en.wikipedia.org/wiki/Intrinsically_disordered_proteins | 2026-02-12 |

### 1.2 Key Evidence Points

1. IDRs are contiguous segments where per-residue disorder scores exceed a threshold — Campen et al. (2008)
2. TOP-IDP prediction cutoff = 0.542, window = 21 residues — Campen et al. (2008)
3. IDRs can be classified by amino acid composition biases (proline-rich, acidic, basic, Ser/Thr-rich) — van der Lee et al. (2014)
4. Long IDRs (>30 residues) are functionally significant — Ward et al. (2004), Wikipedia citing Ward
5. The implementation scores residues using normalized TOP-IDP values and builds regions from contiguous runs exceeding the threshold

### 1.3 Documented Corner Cases

1. Empty predictions list → no regions
2. All residues ordered → no regions
3. All residues disordered → one region spanning entire sequence
4. Region at end of sequence (trailing region must be captured)
5. Short runs below minLength must be excluded
6. Region exactly at minLength boundary

### 1.4 Known Failure Modes / Pitfalls

1. Off-by-one in trailing region detection — if the region extends to the last residue, the "else" branch is never hit; end-of-loop handling needed
2. Window boundary effects blur order/disorder transitions — Campen et al. (2008)

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `IdentifyDisorderedRegions(predictions, threshold, minLen)` | DisorderPredictor | Canonical (private) | Tested indirectly via `PredictDisorder()` |
| `ClassifyDisorderedRegion(region)` | DisorderPredictor | Canonical (private) | Tested indirectly via `PredictDisorder()` |
| `PredictDisorder(sequence, windowSize, threshold, minRegionLength)` | DisorderPredictor | Public API | Entry point for testing both canonical methods |
| `ClassifyRegionFlavorMobiDbLite(regionSequence)` | DisorderPredictor | Canonical (public, opt-in) | Sourced MobiDB-lite 3.0 disorder-flavor label (Necci et al. 2020); does not affect boundaries |
| `PredictFlavorSubregionsMobiDbLite(sequence, regions?, lcMask?)` | DisorderPredictor | Canonical (public, opt-in) | Verbatim port of MobiDB-lite v3 `get_region_features` (7-residue mirrored window, math_morphology rmax 5, merge, runs ≥ 10 within IDRs) |
| `PredictDisorderRegions(sequence, …)` | DisorderPredictor | Public API | Alias of `PredictDisorder` (R2-A7.1): `RegionType` = flavor name (the `Confidence` member was deleted, R3-A8.2), never blocked by the limitation policy |
| ~~`PredictDisorderLegacyHeuristics`~~ | DisorderPredictor | deleted (R3-A8.2) | Former `[Obsolete]` legacy overload (unsourced `Confidence`, 0.25 labels); its tests were re-pointed to `PredictDisorder` (boundaries unchanged) or removed |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | All regions have Start ≥ 0 and End < sequence.Length | Yes | Algorithm definition |
| INV-2 | Region.End ≥ Region.Start for every region | Yes | Algorithm definition |
| INV-3 | Region length (End - Start + 1) ≥ minRegionLength | Yes | Algorithm definition |
| INV-4 | Regions are non-overlapping and sorted by Start | Yes | Single-pass scan |
| INV-5 | MeanScore is in [0, 1] (normalized TOP-IDP range) | Yes | Campen et al. (2008) |
| INV-6 | ScoreMargin = MeanScore − 0.542 | Yes | Campen (2008) cut-off |
| INV-7 | RegionType == Flavor.ToString() (MobiDB-lite 3.0 flavor name) | Yes | Necci (2020) |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | AllOrderedProducesNoRegions | 30×W (lowest TOP-IDP, -0.884) → no disordered regions | 0 regions | Campen (2008) Table 2 |
| M2 | AllDisorderedProducesOneRegion | 30×P (highest TOP-IDP, 0.987) → one region spanning entire sequence | 1 region, Start=0, End=29 | Campen (2008) Table 2 |
| M3 | RegionBoundariesCorrect | Verify Start and End are correct for a known disordered sequence | Start ≥ 0, End < len, End ≥ Start | Algorithm definition |
| M5 | MinLengthFiltering | Disordered region shorter than minLength is excluded | 0 regions | Algorithm definition |
| M6 | TrailingRegionCaptured | Disorder at end of sequence → region includes last residue | Region.End = len - 1 | Algorithm definition |
| M7 | Flavor_ProlineRich | 30×P region → flavor "ProlineRich" | RegionType = "ProlineRich" | Necci (2020); MobiDB-lite `states.py` |
| M8 | Flavor_NegativePolyelectrolyte | 30×E region → flavor "NegativePolyelectrolyte" | RegionType = "NegativePolyelectrolyte" | Necci (2020); MobiDB-lite `states.py` |
| M9 | Flavor_PositivePolyelectrolyte | 30×K region → flavor "PositivePolyelectrolyte" | RegionType = "PositivePolyelectrolyte" | Necci (2020); MobiDB-lite `states.py` |
| M10 | Flavor_Polar | 30×S region → flavor "Polar" | RegionType = "Polar" | Necci (2020); MobiDB-lite `states.py` |
| M11 | ~~LongIdrClassification~~ | deleted (R3-A8.2): unsourced length label | - | - |
| M12 | ~~StandardIdrClassification~~ | deleted (R3-A8.2) | - | - |
| M13 | ~~ConfidenceInRange~~ | deleted (R3-A8.2): `Confidence` removed | - | - |
| M14 | RegionsNonOverlapping | Multiple regions do not overlap | No start/end intersection | Algorithm definition |
| F1 | FlavorPolyampholyte | `RKDERKDE`: FCR=1.0>0.35, NCPR=0≤0.35 | `Polyampholyte` | Necci (2020); Das & Pappu (2013); `states.py:get_disorder_class` |
| F2 | FlavorPositivePolyelectrolyte | `RKRKRKRKRR`: f₊=1.0>0.35 | `PositivePolyelectrolyte` | Necci (2020); `get_disorder_class` |
| F3 | FlavorNegativePolyelectrolyte | `DEDEDEDEDD`: f₋=1.0>0.35 | `NegativePolyelectrolyte` | Necci (2020); `get_disorder_class` |
| F4 | FlavorChargeBeatsComposition | `RKRKPPPPPP`: FCR=0.4>0.35, f₊>0.35 (charge tested first) | `PositivePolyelectrolyte` | Necci (2020); `consensus.py` priority |
| F5 | FlavorFcrExactlyThreshold | f₊=0.35 (FCR=0.35, not >0.35) → no comp. | `WeaklyCharged` | Necci (2020); strict `>` in `get_disorder_class` |
| F6 | FlavorCysteineRich | `CCCCAAAAAA`: C=0.4≥0.32 | `CysteineRich` | Necci (2020); `is_enriched(threshold=0.32)` |
| F7 | FlavorProlineRich | `PPPPAAAAAA`: P=0.4≥0.32 | `ProlineRich` | Necci (2020); `is_enriched` |
| F8 | FlavorGlycineRich | `GGGGAAAAAA`: G=0.4≥0.32 | `GlycineRich` | Necci (2020); `is_enriched` |
| F9 | FlavorPolar | `SSTTNNQQAA`: {S,T,N,Q}=0.8≥0.32 | `Polar` | Necci (2020); `is_enriched(['S','T','N','Q'])` |
| F10 | FlavorCompositionPriority | `CCCCPPPPAA`: C and P both 0.4, C first | `CysteineRich` | Necci (2020); `consensus.py` C→P→G→polar |
| F11 | FlavorThresholdInclusive | 8/25 C = 0.32 exactly (`≥`) | `CysteineRich` | Necci (2020); `s >= threshold` |
| F12 | FlavorJustBelowThreshold | 7/25 C = 0.28 < 0.32 | `WeaklyCharged` | Necci (2020); `s >= threshold` |
| F13 | FlavorNoEnrichmentFallback | hydrophobic stretch, FCR=0, none enriched | `WeaklyCharged` | Necci (2020) |
| F15 | FlavorNullOrEmptyThrows | null / "" region sequence | `ArgumentException` | Input validation |
| F16 | FlavorBoundariesUnchanged | 30×P region stays `[0,29]`; flavor `ProlineRich` | Start=0, End=29 | Boundaries from TOP-IDP (Campen 2008), unaffected |
| FS1 | FlavorSubregions two blocks | A10+(RK)7+A11+P13+A10, IDR [0,57], no LC | PPE (9,24), ProlineRich (34,48) | MobiDB-lite v3 code run verbatim |
| FS2 | FlavorSubregions α-synuclein | TOP-IDP IDRs of >= 20 residues (10–43,47–66,94–139; `minRegionLength: 20`), no LC | PA (94,104), NPE (111,139); region-level label of 94–139 = PA | MobiDB-lite v3 code run verbatim |
| FS3 | LC beats polar | W10+(SQ)10+W10, LC mask 10–29 | LowComplexity (10,29); without mask Polar (9,30) | `consensus.py` priority G → LC → polar |
| FS4 | Morphology closes short gaps | E12+A3+E12 / E12+A8+E12 | NPE (0,26) / NPE (0,12),(19,31) | `states.py:math_morphology(rmax=5)` |
| FS5 | Min length 10 within IDR | E30, IDR (5,13) / (5,14) | none / NPE (5,14) | `feature_len_thr=10` |
| FS6 | Windowed split | G12+D12 | GlycineRich (0,10), NPE (11,23); region-level NPE | MobiDB-lite v3 code run verbatim |
| FS7 | Short / lowercase | "RK"; 12×e | none; NPE (0,11) | `tokenize` n = L−1 for short input |
| FS8 | Invalid input | "", null, mask length ≠ L, region out of range / End<Start | ArgumentException / ArgumentOutOfRangeException | Input validation |
| R1 | PredictDisorder α-synuclein | P37840 | (10,43,WeaklyCharged),(47,66,WeaklyCharged),(94,139,Polyampholyte) MeanScore 0.5851639426, 0.5699485887, 0.6185213383 | Independent Python TOP-IDP recompute (Campen 2008) |

---

## Audit A14.3 additions (B15, 2026-12-23)

`DisorderedRegion` gained two sourced init properties: `ScoreMargin` = MeanScore − 0.542 (Campen 2008 cut-off; plain distance, no calibration) and `Flavor` = `ClassifyRegionFlavorMobiDbLite(region residues)` (MobiDB-lite 3.0, Necci 2020; Das & Pappu 2013). `RegionType` (library 0.25 composition rule) and `Confidence` (= ScoreMargin / (1 − 0.542) clamped, a rescaling of the margin) were legacy library conventions; **retired in R2-A7.1**: the default `PredictDisorder` now returns `RegionType = Flavor.ToString()` and `Confidence = NaN` (obsolete), under every limitation mode; the legacy values exist only in the `[Obsolete]` `PredictDisorderLegacyHeuristics` (the DISORDER-REGION-001 guard now applies only there). The legacy-label tests (M7–M13, C1, C3, confidence formula) call that overload; new tests lock the α-synuclein flavor names (WeaklyCharged, WeaklyCharged, Polyampholyte; independent Python re-implementation of the MobiDB-lite rule), Strict-mode success and legacy-vs-default boundary identity. MCP `predict_disorder` lost `includeConfidence`/`confidence`. Tests: `DisorderPredictor_PolicyValues_Tests` (ScoreMargin identity, Confidence = rescaled margin, Flavor == MobiDB-lite classifier for P/E/K/EK/G/S regions, legacy RegionType still reported). MCP `predict_disorder` regions carry `scoreMargin` and `flavor`.

---

## Audit A22 additions (B15, 2026-12-23) — `DisorderPredictor_MobiDbLite_Tests.cs` (56 tests)

| ID | Test | Reference value |
|---|---|---|
| R1 | `Flavor_V3_MatchesReferenceV3_AllRows` (400 fixtures) | `get_region_features` of `BioComputingUP/MobiDB-lite@v3` (`mdb_flavor_v3v4.tsv`, column v3) |
| R2 | `Flavor_V4_MatchesReferenceMain_AllRows` (400 fixtures), `Flavor_DefaultReleaseIsV4`, `Flavor_V3AndV4_DifferExactlyWhereReferenceDiffers` (20 differing rows) | `get_region_features` / `_bin` of `main` (MobiDB-lite 4.0) |
| R3 | `GlobPlot_MatchesMobiDbLiteReference` × 10 sequences | `globplot.run` (TISEAN `sav_gol`) |
| R4 | `DisEmbl_HotLoopsAndRem465_MatchReference` × 10 sequences, missing array → `FormatException` | `disembl.run` with the compiled `disembl.c` on synthetic weight headers |
| R5 | `Iupred1_LongAndShort_MatchIupredStringProgram` × 9 sequences × 2 modes, sign convention, contracts | `iupred_string` binary on synthetic `ss`/`histo`/`ss_casp`/`histo_casp` |
| R6 | `Consensus_MatchesMobiDbLiteReference` × 7 cases (full, `--round`, forced subset, threshold 0.5, flavor-rich, 60-residue, merge) | `predict()` post-processing, `dilate`, `erode`, `merge_long_disordered_regions`, `get_regions`, `get_region_features` of `main` |
| R7 | missing predictor without `force` names it; wrong-length scores excluded; contracts (thresholds, 0.625) | – |

Real-file parity (not committed): IUPred 1.0 long/short, GlobPlot, DisEMBL equal the programs exactly; consensus regions/sub-regions equal `mobidb_lite` for α-synuclein and p53 (Evidence).

## Audit R3-H1 (B15, F118): ESpritz-D/-N/-X — `DisorderPredictor_Espritz_Tests.cs` (12 tests)
| id | test | oracle |
|---|---|---|
| E1 | `SyntheticEnsemble_EqualsBrnnLibraryDriver_AllRows` (546 rows: random-weight networks, context 1 / shortcut 2 / Atchley input) | Pollastri BRNN library compiled from Porter5, 1e-9 |
| E2 | `RealModelFiles_EqualBrnnLibraryDriver` D/N/X (8 sequences each; needs `SEQERON_ESPRITZ_DATA`, otherwise ignored) | same, real model files of MobiDB-lite `bin/ESpritz` |
| E3 | case folding, non-standard letters = zero vectors, thresholds = `MobiDbLiteStateThresholds`, states, member scores, consensus with library scores, invalid inputs, `LoadFromDirectory` | spec / MobiDB-lite `consensus.py` |
MCP: `PredictMobiDbLiteConsensus_EspritzDirectory_ComputesTheThreeEspritzTracks` (agreement = votes of the driver scores + GlobPlot). Unconfirmed against the original `disbin` programs: Atchley scale, X/U/B/Z handling, first p53 region (Docker package `tools/review/docker/B15/espritz/`).
R4-A3 (F156): MCP `predict_espritz` (flavour D/N/X, `espritzDirectory` / `SEQERON_ESPRITZ_DATA`, scores + MobiDB-lite threshold + states): `DisorderEspritzToolTests` (8 tests: 5 oracle sequences x 3 flavours equal to the BRNN 3.01 driver at 1e-9, thresholds, server variable, argument errors) + the stdio contract example.

## Audit R3-A7 (B15): default `minRegionLength`

`PredictDisorder` / `PredictDisorderRegions` / MCP `predict_disorder` default `minRegionLength` is 1 (`DisorderPredictor.CampenMinRegionLength`): Campen et al. 2008 classify single residues and define no minimum region length, so every maximal run is a region; the former default 5 had no source. MobiDB-lite's 20 (`MobiDbLiteMinRegionLength`, `get_regions(min_length=20)`) is passed explicitly. Tests `PredictDisorder_DefaultMinRegionLength_IsOne_EveryMaximalRunIsARegion` and `PredictDisorder_ExplicitMinRegionLength_FiltersTheRuns`: `NNNNNNNNPNNNNNNPPENNNNNNNNPNNNNN`, window 3 -> runs [7,9], [14,18], [25,27] with mean scores 0.650810618207732 / 0.7636557990379476 / 0.650810618207732 (independent Python evaluation of the TOP-IDP scale); `minRegionLength` 5 keeps [14,18], 20 none.

## Audit R4-A4 (B15): NaN / infinite thresholds

Contract: a threshold, cut-off or rate that is NaN or infinite raises `ArgumentOutOfRangeException` (`ArgumentException` for option records) at the call, never an empty / all-region result (a NaN made every comparison false). `ArgumentGuard.ThrowIfNotFinite` is the shared check. Oracle: the exception contract with the parameter name asserted per case. Tests: `DisorderPredictor_NonFiniteThreshold_Tests` (`PredictDisorder`, `PredictDisorderRegions`, empty sequence, finite extremes still valid, MobiDB-lite consensus `threshold`, ESpritz `atchleyScale`; 3 non-finite values each); MCP `PredictDisorder_NonFiniteThreshold_Throws`, `PredictMobiDbLiteConsensus_NonFiniteThreshold_Throws`.
