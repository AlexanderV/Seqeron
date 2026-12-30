# Disordered Region Detection

| Field | Value |
|-------|-------|
| Algorithm Group | ProteinPred |
| Test Unit ID | DISORDER-REGION-001 |
| Related Projects | Seqeron.Genomics |
| Implementation Status | Implemented (sourced defaults: TOP-IDP 0.542 cut, MobiDB-lite flavor; ESpritz members of the consensus are computed from the caller's ESpritz model files, conventions partly unconfirmed) |
| Last Reviewed | 2026-12-25 (campaign review B15, audit R2-A11) |

## 1. Overview

Disordered region detection in this repository converts residue-level disorder calls into contiguous intrinsically disordered regions and annotates each emitted region with a mean score, the TOP-IDP score margin and a MobiDB-lite 3.0 disorder flavor. The region boundaries are derived from the `PredictDisorder(...)` residue predictions returned by the TOP-IDP-based disorder scorer in the same source file ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)). Region classification is deterministic and rule-based (MobiDB-lite 3.0 thresholds, verbatim from the reference code) ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs); [DisorderPredictor_DisorderedRegion_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_DisorderedRegion_Tests.cs)).

> **R2-A7.1 / R3-A8.2 (legacy members deleted).** The result carries only sourced attributes: `MeanScore`, `ScoreMargin = MeanScore − 0.542` (Campen 2008) and `Flavor` (MobiDB-lite 3.0, Necci 2020); `RegionType` is `Flavor.ToString()`. The unsourced rescaled-margin `Confidence`, the `0.25`-cut-off labels (`Proline-rich`/`Acidic`/`Basic`/`Ser/Thr-rich`/`Long IDR`/`Standard IDR`), `CalculateConfidence`, `ClassifyDisorderedRegion` and the `[Obsolete]` `PredictDisorderLegacyHeuristics` were **deleted** in R3-A8.2 (the `DisorderedRegion` record no longer has a `Confidence` member).

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Intrinsically disordered regions are protein segments that do not adopt one persistent folded structure under physiological conditions. They are typically enriched in polar or charged residues and are often discussed in the context of signaling, regulation, flexible linkers, and molecular recognition (Dunker et al. 2001; van der Lee et al. 2014). The repository models IDRs as contiguous stretches of residues whose upstream TOP-IDP scores exceed the active disorder threshold ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)).

### 2.2 Core Model

Let `predictions` be the ordered residue-level output of `PredictDisorder(...)`. The region detector performs a single forward scan and emits each maximal contiguous run of residues for which `IsDisordered` is `true`, provided that the run length is at least `minRegionLength` ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)). For an emitted region of length $L$ with constituent residue scores $s_1, \dots, s_L$:

$$
\mathrm{MeanScore} = \frac{1}{L} \sum_{k=1}^{L} s_k
$$

The `0.542` cutoff comes from Campen et al. (2008) ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)); `ScoreMargin = MeanScore − 0.542` is its plain distance (no calibration is claimed). Region labels are the MobiDB-lite 3.0 flavors (section 4.2 / `ClassifyRegionFlavorMobiDbLite`).

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Emitted regions are non-overlapping and sorted by increasing start position. | The detector scans left to right and closes one run before opening the next; the tests assert sorted, non-overlapping output ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs); [DisorderPredictor_DisorderedRegion_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_DisorderedRegion_Tests.cs)). |
| INV-02 | Every emitted region has length greater than or equal to `minRegionLength`. | Runs are yielded only after the `length >= minLength` check, and the tests verify both exact-minimum inclusion and below-minimum exclusion ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs); [DisorderPredictor_DisorderedRegion_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_DisorderedRegion_Tests.cs)). |
| INV-03 | `ScoreMargin = MeanScore − 0.542` and `RegionType == Flavor.ToString()`. | Both are set in the single `MakeRegion` constructor call; the tests assert them ([DisorderPredictor_PolicyValues_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_PolicyValues_Tests.cs)). |
| INV-04 | A homopolymeric emitted region has `MeanScore` equal to the corresponding normalized TOP-IDP residue score. | Every residue in the run contributes the same score, so the region mean equals that constant value; the tests verify this for `P`, `E`, `K`, and `S` runs ([DisorderPredictor_DisorderedRegion_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_DisorderedRegion_Tests.cs)). |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `sequence` | `string` | required | Protein sequence that is first converted into residue-level disorder calls. | `null` or empty input returns no regions because `PredictDisorder(...)` returns an empty result ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)). |
| `windowSize` | `int` | `21` | Upstream TOP-IDP window width used before region extraction. | Region boundaries depend on the residue-level scores produced with this window size. |
| `disorderThreshold` | `double` | `0.542` | Upstream residue-level cutoff that determines which positions enter a region run. | The detector consumes `ResiduePrediction.IsDisordered`; default matches the TOP-IDP cutoff from Campen et al. (2008). |
| `minRegionLength` | `int` | `1` (`CampenMinRegionLength`) | Minimum contiguous run length required for emission. | Campen 2008 classifies single residues and defines no minimum, so every maximal run is a region (the former default 5 had no source, audit R3-A7.3); MobiDB-lite reports consensus IDRs of at least 20 (`MobiDbLiteMinRegionLength`): pass it explicitly. |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `DisorderedRegions` | `IReadOnlyList<DisorderedRegion>` | Region list returned inside `DisorderPredictionResult`. |
| `DisorderedRegions[*].Start` | `int` | 0-based inclusive start index of the emitted run. |
| `DisorderedRegions[*].End` | `int` | 0-based inclusive end index of the emitted run. |
| `DisorderedRegions[*].MeanScore` | `double` | Arithmetic mean of `DisorderScore` over the region's residues. |
| `DisorderedRegions[*].RegionType` | `string` | Name of `Flavor` (MobiDB-lite 3.0: `Polyampholyte`, `PositivePolyelectrolyte`, `NegativePolyelectrolyte`, `CysteineRich`, `ProlineRich`, `GlycineRich`, `Polar`, `WeaklyCharged`). |

### 3.3 Preconditions and Validation

Disordered region detection is the public `DisorderPredictor.PredictDisorderRegions(...)` (regions of the `PredictDisorder` score; `PredictFlavorSubregionsMobiDbLite` takes regions from the caller or from `PredictMobiDbLiteConsensus`); `PredictDisorder(...)` uppercases the sequence and short-circuits on `null` or empty input ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)). Region coordinates are 0-based and inclusive, as shown by the tests that assert exact start and end values for full-span, leading, central, and trailing regions ([DisorderPredictor_DisorderedRegion_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_DisorderedRegion_Tests.cs)). Unknown residues affect region detection only through the upstream residue scorer documented in [Disorder_Prediction.md](Disorder_Prediction.md).

## 4. Algorithm

### 4.1 High-Level Steps

1. Obtain residue-level predictions from `PredictDisorder(...)`.
2. Scan the prediction list from left to right and open a region when the first `IsDisordered` residue in a run is encountered.
3. Extend the current run while `IsDisordered` remains `true`.
4. When the run ends, emit the region only if its length is at least `minRegionLength`, then compute `MeanScore`, `ScoreMargin`, `Flavor` and `RegionType`.
5. After the scan, apply the same emission rule once more if the sequence ended inside a disordered run.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

The detector uses `MeanScore = scoreSum / length` for each emitted run and `ScoreMargin = MeanScore − 0.542`; `Flavor` is `ClassifyRegionFlavorMobiDbLite` of the run's residues and `RegionType` its name ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)).

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| Region extraction from an existing prediction list of length `n` | `O(n)` | `O(r)` | One forward scan; `r` is the number of emitted regions. |
| End-to-end region detection via `PredictDisorder(...)` | `O(nw) + O(n)` | `O(n)` | The upstream residue scorer dominates with window size `w`; region extraction is linear afterward ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)). |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)

- `DisorderPredictor.PredictDisorder(string, int, double, int)`: public API that computes residue scores and returns the final `DisorderedRegions` list.
- `DisorderPredictor.IdentifyDisorderedRegions(List<ResiduePrediction>, double, int)`: private helper that scans contiguous disordered runs and emits region records.
- `DisorderPredictor.ClassifyRegionFlavorMobiDbLite(string)`: public **opt-in** helper that labels a region sequence with the deterministic MobiDB-lite 3.0 disorder flavor (the source of `DisorderedRegion.Flavor`; does not affect boundaries).
- `DisorderPredictor.PredictFlavorSubregionsMobiDbLite(string, regions?, lowComplexityMask?)`: public verbatim port of the full MobiDB-lite v3 feature step (`consensus.py:get_region_features`, merge = true): per-residue flavor from a mirrored 7-residue window (`tokenize(n = 9//2 − 1 = 3)`), per-flavor `math_morphology(rmax = 5)`, hierarchical merge (PA > PPE > NPE > C > P > G > LC > polar), runs ≥ 10 residues inside each caller-supplied IDR (0-based inclusive). Returns `FlavorSubregion(Start, End, Flavor)`; `DisorderFlavor.LowComplexity` is produced only here.
- `DisorderPredictor.PredictDisorderRegions(...)`: identical to `PredictDisorder` (kept as an alias).
- MCP tool `predict_disorder` calls `PredictDisorder` (works under Strict/Moderate/Permissive; no `confidence` field; `regionType` = flavor name). The `includeConfidence` option was removed (R2-A7.1); `PredictDisorderLegacyHeuristics` was deleted (R3-A8.2).

**Supporting tests:** [DisorderPredictor_DisorderedRegion_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_DisorderedRegion_Tests.cs), [DisorderPredictor_RegionFlavor_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_RegionFlavor_Tests.cs)

### 5.2 Current Behavior

The repository computes region boundaries from the `IsDisordered` flag already stored in each `ResiduePrediction`; the `threshold` argument passed into `IdentifyDisorderedRegions(...)` is forwarded from the caller but is not used inside the scan itself ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)). `Start` and `End` are emitted as inclusive indices. A trailing run is handled after the loop so regions that reach the last residue are not dropped. The private helpers are tested indirectly through the public `PredictDisorder(...)` entry point ([DisorderPredictor_DisorderedRegion_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_DisorderedRegion_Tests.cs)).

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Contiguous-run detection over residue-level disorder calls, with emission only for runs whose length meets `minRegionLength`.
- Deterministic output ordering and inclusive run boundaries verified by the tests.
- The **opt-in** MobiDB-lite 3.0 disorder-flavor labelling (`ClassifyRegionFlavorMobiDbLite`) reproduces the reference scheme verbatim: the Das & Pappu (2013) charge classes (FCR/NCPR thresholds `> 0.35` from `states.py:get_disorder_class`) and the composition classes at the `≥ 0.32` enrichment threshold in the priority order C → P → G → polar `{S,T,N,Q}` (`states.py:is_enriched`, `consensus.py:get_region_features`) — Necci et al. (2020) ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs); [DisorderPredictor_RegionFlavor_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_RegionFlavor_Tests.cs)).

**Intentionally simplified:**

- The former `RegionType` `0.25` enrichment cutoff and `Confidence` formula (repository heuristics, not published) were deleted (R3-A8.2); the result uses the sourced MobiDB-lite flavor (`ClassifyRegionFlavorMobiDbLite`); MobiDB-lite defines no per-region confidence, so none is reported ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)).
- MobiDB-lite assigns flavors per residue from a sliding window; `ClassifyRegionFlavorMobiDbLite` applies the same deterministic function to the **whole region** (for the charge class this equals MobiDB-lite's own region-level Pappu label, `set_pappu_classes_per_region`). The full per-residue algorithm is `PredictFlavorSubregionsMobiDbLite`, cross-checked 400/400 against the verbatim v3 Python code (review 2026-09). Note: the paper says "nine residues", but the v3 code tokenizes with n = 9//2 − 1 = 3 (7-residue windows); the code is followed.

**Not implemented (state 2026-12-30):**

- Nothing of the MobiDB-lite region/flavor/consensus pipeline is missing. ESpritz-D/-N/-X are implemented as `PredictEspritz` (BRNN 3.01 forward pass of the caller's model files; the files are non-commercial and not bundled; B15 F118). What remains is a verification, not a missing method: the Atchley scale, the zero vector for non-standard letters and the first p53 region (33-97 here against 47-95 from `mobidb_lite`) are unconfirmed against the closed `disbin` programs - DOABLE, halted and owner-run (worklist H1, Docker package `tools/review/docker/B15/espritz`). `PredictFlavorSubregionsMobiDbLite` takes the IDRs from the caller (e.g. TOP-IDP) or from `PredictMobiDbLiteConsensus`; its default low-complexity track is the in-library SEG (`PredictLowComplexityRegions`, see DISORDER-LC-001) unless an exact `seg -x` mask is supplied. No other IDR sub-type classifier is part of this unit (MobiDB-lite defines the flavors above and nothing else).

**MobiDB-lite consensus (A22).** `PredictMobiDbLiteConsensus` is `consensus.py:predict` of MobiDB-lite 4.0: state = score ≥ per-predictor threshold (DisEMBL hot loops 0.086, REM465 0.5, ESpritz-D 0.5072, -N 0.3089, -X 0.1434, GlobPlot 0, IUPred long 0.5, short 0.5); agreement ≥ 0.625 (5/8); `dilate(3)`/`erode(3)`; repeated `1{21,}0{1,10}1{21,}` merge; regions ≥ 20 residues; flavor sub-regions (≥ 10). Members implemented from their open algorithms with caller-supplied parameter files (licences forbid bundling): `PredictIupred1` (`iupred_string.c`, files `ss`, `histo`, `ss_casp`, `histo_casp`), `PredictGlobPlot` (Russell/Linding scale, TISEAN `sav_gol -D1 -n10,10`), `PredictDisEmbl` (DisEMBL 1.4 `disembl.c`, weights parsed from `russel.h`/`bfactor.h`/`missing.h`, `sav_gol -n8,8`, clip ≥ 0). On the real files the three members equal the MobiDB-lite programs exactly (difference 0.0 on α-synuclein, p53 and a 40-mer), and with the real ESpritz scores the consensus regions and sub-regions equal `mobidb_lite` (α-synuclein 100–140 + Negative Polyelectrolyte 112–140; p53 47–95, 282–325, 351–393 + Proline-rich 69–90, Polyampholyte 282–299, Positive Polyelectrolyte 365–384).

**Release option (A22.1).** MobiDB-lite 4.0 (`main`) differs from v3 only in the 7-residue windowing `_bin(size=7)`: the first three residues all reuse the window of residue 0, the last two residues get truncated windows (`x = L − (i + n) + 1`), and n is not reduced for L < 4. `MobiDbLiteRelease.V4` (default, the code that produces the current MobiDB annotations) and `V3` are both implemented; 400 fixtures (20 where the releases differ) match the respective reference code exactly.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| - | none open | - | - | - | The 0.25 cut-off labels and the rescaled-margin `Confidence` (former rows 1-2) were deleted in R3-A8.2. |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| All ordered sequence such as `new string('W', 30)` | Emits no disordered regions. | Verified by the tests for the lowest TOP-IDP anchor sequence ([DisorderPredictor_DisorderedRegion_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_DisorderedRegion_Tests.cs)). |
| Fully disordered sequence such as `new string('P', 30)` | Emits one region spanning the full sequence. | The tests assert the exact `[0, 29]` bounds for this case ([DisorderPredictor_DisorderedRegion_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_DisorderedRegion_Tests.cs)). |
| Trailing disordered run | The final run is emitted after the scan ends. | Explicit end-of-loop handling in `IdentifyDisorderedRegions(...)`; tested with `W10 + P20` producing `[11, 29]` ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs); [DisorderPredictor_DisorderedRegion_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_DisorderedRegion_Tests.cs)). |
| `disorderThreshold` NaN or ±infinity | `ArgumentOutOfRangeException` at the call (audit R4-A4.1: a NaN cut-off made every comparison false and returned an empty result silently); the same rule holds for the SEG K1/K2 of `PredictLowComplexityRegions`, the agreement `threshold` of `PredictMobiDbLiteConsensus` and the `atchleyScale` of `PredictEspritz`. | Contract of the public API; finite cut-offs (the sourced 0.542, 0.625, 2.2/2.5) are unchanged. |
| Run shorter than `minRegionLength` | The run is excluded from `DisorderedRegions`. | Verified by the exact-minimum and below-minimum tests ([DisorderPredictor_DisorderedRegion_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_DisorderedRegion_Tests.cs)). |

### 6.2 Limitations

Region detection depends entirely on the upstream TOP-IDP residue calls produced by `PredictDisorder(...)`, so any residue-level false positive or false negative changes the emitted boundaries. The region API is public (`PredictDisorderRegions` for the TOP-IDP regions, `PredictFlavorSubregionsMobiDbLite` for the per-residue flavor sub-regions); it shares the residue scorer with `PredictDisorder`. `RegionType` is the name of the MobiDB-lite 3.0 `Flavor` (Necci et al. 2020; eight classes), not a heuristic label: `ClassifyRegionFlavorMobiDbLite` classifies the whole region and `PredictFlavorSubregionsMobiDbLite` runs the per-residue feature step; both are deterministic and report no confidence value (MobiDB-lite defines none).

## 7. Examples and Related Material

### 7.1 Worked Example

The region tests include two compact examples that illustrate both boundary detection and label assignment ([DisorderPredictor_DisorderedRegion_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_DisorderedRegion_Tests.cs)):

- `new string('W', 10) + new string('P', 20)` yields one trailing region `[11, 29]` with the default `windowSize = 21` (any `minRegionLength` up to 19 keeps it).
- Default minimum length (R3-A7.3): `NNNNNNNNPNNNNNNPPENNNNNNNNPNNNNN` with `windowSize = 3` yields the three runs `[7, 9]`, `[14, 18]`, `[25, 27]` (mean scores 0.6508, 0.7637, 0.6508; independent Python evaluation of the TOP-IDP scale); `minRegionLength: 5` keeps only `[14, 18]`, `minRegionLength: 20` (MobiDB-lite) none.
- `string.Concat(Enumerable.Repeat("EKQSP", 8))` yields one region of flavor `WeaklyCharged` (no charge or composition class reaches its threshold).
- Opt-in flavor (sourced): `ClassifyRegionFlavorMobiDbLite("RKDERKDE")` returns `Polyampholyte` (FCR `1.0 > 0.35`, NCPR `0.0 ≤ 0.35`); `ClassifyRegionFlavorMobiDbLite("PPPPAAAAAA")` returns `ProlineRich` (P fraction `0.4 ≥ 0.32`); both leave the validated region boundaries unchanged. Windowed flavors: α-synuclein TOP-IDP regions of at least 20 residues (10–43, 47–66, 94–139; the default call also returns the 2-residue run 87–88 `IA`, mean 0.5479) → sub-regions PA 94–104 and NPE 111–139, whereas the whole-region label of 94–139 is PA ([DisorderPredictor_RegionFlavor_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_RegionFlavor_Tests.cs)).

## 8. References

1. Campen A., et al. (2008). "TOP-IDP-Scale: A New Amino Acid Scale Measuring Propensity for Intrinsic Disorder." Protein and Peptide Letters 15(9):956-963.
2. Das R. K., Pappu R. V. (2013). "Conformations of intrinsically disordered proteins are influenced by linear sequence distributions of oppositely charged residues." Proceedings of the National Academy of Sciences of the United States of America 110(33):13392-13397.
3. Dunker A. K., et al. (2001). "Intrinsically disordered protein." Journal of Molecular Graphics and Modelling 19(1):26-59.
4. van der Lee R., et al. (2014). "Classification of intrinsically disordered regions and proteins." Chemical Reviews 114(13):6589-6631.
5. Ward J. J., et al. (2004). "Prediction and functional analysis of native disorder in proteins from the three kingdoms of life." Journal of Molecular Biology 337(3):635-645.
6. Necci M., Piovesan D., Clementel D., Dosztányi Z., Tosatto S. C. E. (2020). "MobiDB-lite 3.0: fast consensus annotation of intrinsic disorder flavors in proteins." Bioinformatics 36(22-23):5533-5534. DOI 10.1093/bioinformatics/btaa1045. PMID 33325498. Reference implementation: BioComputingUP/MobiDB-lite (branch `v3`), `mdblib/states.py`, `mdblib/consensus.py`.
7. [DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)
8. [DisorderPredictor_DisorderedRegion_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_DisorderedRegion_Tests.cs)
9. [DisorderPredictor_RegionFlavor_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_RegionFlavor_Tests.cs)

## MCP exposure

MobiDB-lite flavour classes and sub-regions are the MCP tools `classify_disorder_flavor` and `disorder_flavor_subregions` (option `release` V3/V4); the consensus and its members are `predict_mobidb_lite_consensus`, `predict_globplot`, `predict_iupred1`, `predict_disembl`.
