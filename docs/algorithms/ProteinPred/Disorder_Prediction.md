# Disorder Prediction

| Field | Value |
|-------|-------|
| Algorithm Group | ProteinPred |
| Test Unit ID | DISORDER-PRED-001 |
| Related Projects | Seqeron.Genomics |
| Implementation Status | Implemented (TOP-IDP default; published IUPred2 long / ANCHOR2 available with user-supplied licensed tables) |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Disorder prediction in this repository estimates intrinsic disorder from amino-acid composition using the TOP-IDP propensity scale and a sliding window. For each residue, the score is the average of normalized TOP-IDP values in a local window, and residues at or above the cutoff are labeled disordered (Campen et al. 2008). The public API returns the uppercased sequence, per-residue predictions, contiguous disordered regions, overall disorder content, and mean disorder score through `DisorderPredictionResult` ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)). The source remarks explicitly describe this implementation as a coarse, single-feature heuristic toolkit rather than a competitive multi-feature predictor ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)).

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Intrinsically disordered proteins and intrinsically disordered regions lack a single stable three-dimensional structure under physiological conditions and instead populate dynamic conformational ensembles. These regions are associated with signaling, regulation, and molecular recognition roles, especially where flexible binding or context-dependent folding is required (Dunker et al. 2001).

### 2.2 Core Model

The predictor uses the TOP-IDP amino-acid propensity scale introduced by Campen et al. (2008). For residue $i$, the disorder score is the average normalized propensity across a local window $W_i$:

$$
S_i = \frac{1}{|W_i|} \sum_{c \in W_i} \frac{p(c) - p_{\min}}{p_{\max} - p_{\min}}
$$

where $p_{\min} = -0.884$ for tryptophan and $p_{\max} = 0.987$ for proline (Campen et al. 2008). The repository default cutoff is $0.542$, matching the TOP-IDP decision threshold cited in the code comments and used throughout the tests (Campen et al. 2008; [DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs); [DisorderPredictor_DisorderPrediction_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_DisorderPrediction_Tests.cs)). A residue is classified as disordered when $S_i \ge 0.542$.

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Local amino-acid composition captured by the TOP-IDP scale is sufficient for first-pass disorder ranking. | Predictions can miss context that depends on evolutionary profiles, predicted structure, or trained machine-learning features, which the source remarks explicitly exclude from this implementation ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)). |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Every per-residue disorder score is in `[0, 1]`. | Each recognized TOP-IDP value is normalized between the documented minimum and maximum before window averaging (Campen et al. 2008); the test suite checks this range across diverse inputs ([DisorderPredictor_DisorderPrediction_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_DisorderPrediction_Tests.cs)). |
| INV-02 | The algorithm is deterministic for a fixed input sequence and parameter set. | The scoring path uses fixed lookup tables, arithmetic, and thresholding with no random state ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)). |
| INV-03 | Residues are marked disordered exactly when their averaged score is greater than or equal to the active threshold. | `CalculatePerResidueScores(...)` computes `isDisordered = score >= threshold` in the implementation ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)). |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `sequence` | `string` | required | Protein sequence to score residue by residue. | `null` or empty input returns an empty result instead of throwing ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)). |
| `windowSize` | `int` | `21` | Width of the local scoring window used for TOP-IDP averaging (centered, ⌊w/2⌋ residues each side, truncated at termini). | Must be ≥ 1, otherwise `ArgumentOutOfRangeException` (2026-09 review). Campen et al. (2008) use an odd window (21); an even `w` spans `w + 1` residues. |
| `disorderThreshold` | `double` | `0.542` | Score cutoff used to set `ResiduePrediction.IsDisordered`. | Default matches the TOP-IDP cutoff cited in the code comments and tests (Campen et al. 2008; [DisorderPredictor_DisorderPrediction_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_DisorderPrediction_Tests.cs)). |
| `minRegionLength` | `int` | `1` | Minimum contiguous run length used when constructing `DisorderedRegions` (default 1 = every maximal run: Campen 2008 defines no minimum, the former 5 had no source, R3-A7.3; MobiDB-lite uses 20). | Applied after residue-level scoring; shorter runs are omitted from the region list ([Disordered_Region_Detection.md](Disordered_Region_Detection.md)). |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `Sequence` | `string` | Uppercased input sequence, or `""` when the input is `null` or empty. |
| `ResiduePredictions` | `IReadOnlyList<ResiduePrediction>` | One entry per input residue, each containing `Position`, `Residue`, `DisorderScore`, and `IsDisordered`. |
| `DisorderedRegions` | `IReadOnlyList<DisorderedRegion>` | Contiguous disordered runs detected from the residue predictions; region semantics are documented in [Disordered_Region_Detection.md](Disordered_Region_Detection.md). |
| `OverallDisorderContent` | `double` | Fraction of residues whose `IsDisordered` flag is `true`. |
| `MeanDisorderScore` | `double` | Arithmetic mean of all `ResiduePrediction.DisorderScore` values. |

### 3.3 Preconditions and Validation

`PredictDisorder(...)` uppercases the sequence with `SequenceCase.ToUpperAscii` (ASCII-only; U+017F is not folded to `S`, F6 / R6-A8) and returns an empty `DisorderPredictionResult` when the input is `null` or empty ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)). Characters that are absent from the TOP-IDP lookup table are preserved in `ResiduePrediction.Residue`, but `CalculateDisorderScore(...)` excludes them from the propensity average; if a window contains no recognized residues, the returned score is `0.0` ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)). `ResiduePrediction.Position` is 0-based, and the tests verify that mixed-case and lowercase inputs produce the same scores as uppercase input ([DisorderPredictor_DisorderPrediction_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_DisorderPrediction_Tests.cs)).

## 4. Algorithm

### 4.1 High-Level Steps

1. Return an empty result immediately when the input sequence is `null` or empty.
2. Uppercase the sequence.
3. For each residue position, construct the local window, normalize each recognized TOP-IDP value, and average the normalized values.
4. Compare the average against the active threshold to populate `ResiduePrediction.IsDisordered`.
5. Aggregate residue predictions into contiguous disordered regions and compute summary statistics for the result object.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| Per-residue scoring for sequence length `n` and window size `w` | `O(nw)` | `O(n)` | Each residue recomputes a window average in `CalculatePerResidueScores(...)`. |
| End-to-end `PredictDisorder(...)` result construction | `O(nw) + O(n)` | `O(n)` | Region extraction and summary statistics are linear after residue scoring ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)). |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)

- `DisorderPredictor.PredictDisorder(string, int, double, int)`: public entry point returning residue-level predictions, region calls, and summary statistics.
- `DisorderPredictor.CalculatePerResidueScores(string, int, double)`: private helper that creates `ResiduePrediction` records.
- `DisorderPredictor.CalculateDisorderScore(string)`: private helper that computes the normalized TOP-IDP average for one window.
- `DisorderPredictor.GetDisorderPropensity(char)`: public accessor for the raw TOP-IDP table.
- `DisorderPredictor.IsDisorderPromoting(char)`: public check for the Dunker disorder-promoting residue set.
- `DisorderPredictor.CalculateHydropathy(string)`: public Kyte-Doolittle mean hydropathy (GRAVY); delegates to the canonical `SequenceStatistics.CalculateHydrophobicity(string)` (identical to Biopython `ProteinAnalysis.gravy()` for standard residues; non-standard residues skipped).

**Supporting tests:** [DisorderPredictor_DisorderPrediction_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_DisorderPrediction_Tests.cs), [DisorderPredictor_DisorderedRegion_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_DisorderedRegion_Tests.cs)

### 5.2 Current Behavior

The implementation clips edge windows to the available sequence bounds rather than padding them to a fixed width, so terminal residues can be scored from fewer than `windowSize` positions ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)). `OverallDisorderContent` is computed as `disorderedCount / sequence.Length`, and `MeanDisorderScore` is the average of all residue-level scores from the returned prediction list. `DisorderedRegions` are computed internally by the private region-detection helpers documented in [Disordered_Region_Detection.md](Disordered_Region_Detection.md). The public residue-class properties expose sorted cached lists for the disorder-promoting, order-promoting, and ambiguous sets defined in the source file.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- The TOP-IDP propensity table values documented in Campen et al. (2008).
- Normalization against the documented TOP-IDP minimum (`-0.884`) and maximum (`0.987`) before window averaging.
- Default residue classification at the TOP-IDP cutoff `0.542`.

**Additionally implemented (published, reference-reproduced; not the default per-residue score):**

- IUPred2 "long" disorder scores, `DisorderPredictor.PredictIupred2Long(sequence, Iupred2aParameters)`, and ANCHOR2 binding-region scores, `PredictAnchor2` / `PredictMoRFsAnchor2` (Mészáros, Erdős & Dosztányi 2018, NAR 46:W329-W337), ported from the authors' `iupred2a_lib.py`; the C# port reproduces the reference on TP53 (max |Δ| 0 for IUPred2 long, 5.6e-16 for ANCHOR2; see [DISORDER-MORF-001 Evidence](../../Evidence/DISORDER-MORF-001-Evidence.md)). The parameter tables are loaded from the user's licensed IUPred2A distribution (`Iupred2aParameters.Load` / `LoadFromDirectory`) because the ELTE academic licence forbids redistribution, so they are not bundled.
- IUPred2 **short** and **glob** modes and the 2A `new_smoothing` option (`PredictIupred2Short`, `PredictIupred2Glob` with the globular domains, `PredictIupred2Long(..., newSmoothing)`) and **IUPred3** (`PredictIupred3` long/short/glob with `None`/`Medium` (Savitzky-Golay 19/5, `StatisticsHelper.SavitzkyGolayFilter`, scipy `interp` edges) /`Strong` smoothing, `PredictIupred3Glob`, `PredictIupred3Redox`, `PredictIupred3RedoxRegions`), ported from `iupred2a_lib.py` / `iupred3_lib.py` (Erdős & Dosztányi 2021, NAR 49:W297-W303). On the real IUPred2A tables the port equals the unmodified Python libraries to 2.97e-13 over 45 profiles (TP53, α-synuclein, a composite; domains and redox regions identical) and equals the live IUPred3 server (long, short, glob; TP53) to 2.1e-13. The short/glob tables (`iupred2_short_energy_matrix`, `short_histogram`) are caller-supplied like the long ones.
- MoRFchibi 2.0 (`PredictMoRFchibi`, `MoRFchibiParameters`): the four-CNN ensemble of NawarMalhis/MC2 (`C3F2`, seven feature tracks, windows of 10 residues with 250 residues of context, `bayes_evidence` prior correction, 5-point smoothing). The repository has no licence, so the weights and tables are read from the caller's clone; equals the PyTorch reference to 4.8e-7 (single precision) on six sequences.
- metapredict (`PredictMetapredict`, `MetapredictNetwork`, Emenecker, Griffith & Holehouse 2021 Biophys J 120:4312; V1 hidden 5 x 1, V2 10 x 2, V3 52 x 2 + LayerNorm): the one-hot bidirectional LSTM regression of idptools/metapredict (MIT), output clipped to [0, 1], default thresholds 0.42 (V1) / 0.5 (V2, V3). The network files are the caller's copy from the PyPI package (MIT, but trained on labels derived from third-party predictors/AlphaFold, so not redistributed here); equals the PyTorch reference to 2.5e-7 on the real V1/V2/V3 files ([Evidence](../../Evidence/DISORDER-PRED-001-Evidence.md)).
- metapredict domains and pLDDT (audit R4-A7): `PredictDisorderDomains(scores, disorderThreshold, minimumIdrSize, minimumFoldedDomain, gapClosure, overrideFoldedDomainMinSize)` is metapredict's `domain_definition.get_domains` (`predict_disorder_domains_from_external_scores`): cubic Savitzky-Golay smoothing (window 2 x `minimumIdrSize` made odd, scipy `interp` edges, `StatisticsHelper.SavitzkyGolayFilter`), clip to [0, 1], binarisation at the threshold, closing of gaps up to `gapClosure` residues, removal of IDRs shorter than `minimumIdrSize` (the reference's own string replacement, kept bug-compatible), relaxed re-evaluation of folded gaps shorter than `minimumFoldedDomain` / 35 / 20 residues with 0.75 / 0.35 / 0.25 x threshold, merge of adjacent IDRs; the result holds the smoothed score, the IDRs and the folded domains (0-based, half-open, complementary). `PredictMetapredictDomains(sequence, network, ...)` is `predict_disorder_domains(sequence)`: the network score rounded to 4 decimals in single precision (as `predict()`), threshold default = the network's (0.42 V1, 0.5 V2/V3). `PredictPlddt(sequence, network, returnDecimals, asDisorderScore, plddtBase, plddtTop, normalized, roundValues)` is `predict_pLDDT` with the networks `PlddtVersion.V1` (`alpha_fold_networkV7_hs100_nL2_200e_all_prot.pt`, hidden 100 x 2, raw 0-100) and `V2` (`epoch019_val_loss1477.45.ckpt`, hidden 29 x 1 + LayerNorm, raw 0-1 x 100), loaded from the caller's metapredict installation like the disorder networks. The pure-Python and the Cython implementation of `get_domains` agree on all oracle cases; equals the reference on the real V1-V3 / pLDDT files ([Evidence](../../Evidence/DISORDER-PRED-001-Evidence.md)).
- The MobiDB-lite consensus (`PredictMobiDbLiteConsensus`; members `PredictIupred1`, `PredictGlobPlot`, `PredictDisEmbl`; `PredictEspritz` from the caller's ESpritz model files; MCP `predict_espritz`) and the release option (`MobiDbLiteRelease`) of the flavor sub-regions; see [Disordered_Region_Detection.md](Disordered_Region_Detection.md).
- MobiDB-lite disorder-flavor classification of regions (`ClassifyRegionFlavorMobiDbLite`, `PredictFlavorSubregionsMobiDbLite`; see [Disordered_Region_Detection.md](Disordered_Region_Detection.md)).

**Intentionally simplified:**

- The **default** `PredictDisorder` / `PredictDisorderRegions` residue score is the single-feature TOP-IDP composition average (the published Campen et al. 2008 method, applied exactly as published) without evolutionary profiles or trained model components; **consequence:** it is a coarse first-pass screen (Campen's ARV 0.761 on 21-residue windows). The class also carries the published model-based predictors (IUPred1/2A/3, ANCHOR2, DisEMBL, GlobPlot, MoRFchibi 2.0, the MobiDB-lite consensus; their parameter files are the caller's licensed copies); no AUC of those methods is quoted in the library because the CAID benchmark (Necci 2021) reports AUC/Fmax in figures only.

**Not implemented:**

- FoldIndex (`PredictFoldIndex`, MCP `predict_foldindex`; Uversky, Gillespie & Fink 2000; Prilusky et al. 2005): per window (default 51) `2.785 <H> - |<R>| - 1.151`, <H> = mean Kyte-Doolittle hydropathy rescaled `(KD + 4.5) / 9`, <R> = mean net charge at pH 7 (K, R +1; D, E -1); negative = unfolded; `sherloccRounding` reproduces the FoldIndex block of Sherlocc `sherlocc.pl` to 1e-12 (B15 F179).
- IsUnstruct (`PredictIsUnstruct`, MCP `predict_isunstruct`; Lobanov & Galzitskaya 2011): exact Ising-chain probability of an unstructured residue, 21 residue energies + coupling + 171 tag patterns of IsUnstruct 2.02; equals the program compiled from source to 1e-12 (B15 F180).
- RONN (`PredictRonn`, MCP `predict_ronn`; Yang, Thomson, McNeil & Esnouf 2005): ten bio-basis-function networks over ~330 prototype fragments each (BioJava JRONN data `model0..9.rec` and single-precision numerics, RONN's own substitution table, prior 0.53), score = mean over models and covering 19-residue windows; at least 20 residues; equals the BioJava classes compiled from source to 2e-6 (B15 F196).
- DynaMine (`PredictDynaMine`, MCP `predict_dynamine`; Cilia et al. 2013, 2014): backbone / side-chain S2 and PPII, coil, sheet, helix propensities from the additive window models of the b2bTools 3.0.9 wheel (bias + per-offset, per-amino-acid corrections; window by sequence length); equals the wheel's `Predictor.py` to 1e-12 (B15 F197). Both data sets are third-party licensed (GPL-3 / LGPL; owner decision).
- metapredict `predict_all` (`PredictMetapredictAll`), `percent_disorder` (`PercentDisorder`, threshold or domain mode) and the FASTA batch (`PredictMetapredictFasta`, `PredictPlddtFasta`, protfasta `invalid_sequence_action` rules in `PrepareFastaRecords`) are the reference convenience functions on the existing networks (B15 F181).
- Predictors that incorporate evolutionary profiles (PSI-BLAST/HHblits) or predicted secondary structure, and the DisProt-trained deep models flDPnn and SPOT-Disorder (not obtainable as plain-text parameters; see the B15 audit worklist row R3-B5); **users should rely on:** the external tools ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)). metapredict's domain decomposition (`PredictMetapredictDomains`, MCP `predict_disorder_domains`) and its pLDDT networks (`PredictPlddt`, MCP `predict_plddt`) are implemented (B15 F161-F163); the per-residue disorder scores, domains and pLDDT are all available. ESpritz-D/-N/-X (members of the MobiDB-lite consensus) are implemented as `PredictEspritz` from the caller's non-commercial model files (B15 F118; residual convention check against the original `disbin` programs is the owner Docker run H1, `tools/review/docker/B15/espritz/`).

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Non-canonical residues are skipped during TOP-IDP averaging | Assumption | Windows containing unknown symbols are averaged over fewer effective residues; a window with no recognized residues scores `0.0`. | accepted | Implemented in `CalculateDisorderScore(...)`; the tests include an all-unknown input in the score-range checks ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs); [DisorderPredictor_DisorderPrediction_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_DisorderPrediction_Tests.cs)). |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| `null` or empty sequence | Returns an empty result with zero summary statistics. | Explicit short-circuit in `PredictDisorder(...)` ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)). |
| Lowercase or mixed-case input | Produces the same scores as uppercase input. | The method uppercases the sequence first; this is asserted in the tests ([DisorderPredictor_DisorderPrediction_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_DisorderPrediction_Tests.cs)). |
| Window containing only unknown residues | Produces a disorder score of `0.0` for that window. | `CalculateDisorderScore(...)` returns `0` when no recognized residues are counted ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)). |
| `minRegionLength` greater than every disordered run | `DisorderedRegions` is empty even when some residues score above the threshold. | Region emission is filtered after residue scoring; this behavior is exercised in the region tests ([DisorderPredictor_DisorderedRegion_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_DisorderedRegion_Tests.cs)). |

### 6.2 Limitations

The default `PredictDisorder` is the composition-only TOP-IDP window and is a coarse screen; the source remarks ([DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)) point to the model-based members of the same class (IUPred2A/3, MobiDB-lite consensus, MoRFchibi) for publication-grade work. The TOP-IDP score adds no evolutionary profile, predicted structural context, or machine-learned feature. `windowSize < 1` is rejected; `disorderThreshold` and `minRegionLength` are not range-validated. The comparison is `score >= 0.542`, while Campen's index I = −(⟨TOP-IDP⟩ − 0.542) is exactly 0 (neither class) at equality — a measure-zero tie resolved toward disorder.

## 7. Examples and Related Material

### 7.1 Worked Example

The prediction tests use homopolymeric anchor sequences to verify the normalization endpoints and cutoff handling ([DisorderPredictor_DisorderPrediction_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_DisorderPrediction_Tests.cs)):

- `new string('W', 30)` produces an interior disorder score of `0.0`, the normalized minimum.
- `new string('P', 30)` produces an interior disorder score of `1.0` and `OverallDisorderContent = 1.0`.
- Human α-synuclein (UniProt P37840, 140 aa), default parameters, cross-checked against an independent Python re-implementation of the Campen (2008) normalized-scale window mean: score[0] = 0.472134, score[10] = 0.542236 (disordered), score[69] = 0.540684 (ordered), content = 102/140 = 0.728571, mean = 0.576684, regions (0-based inclusive) [10–43], [47–66], [87–88], [94–139] (every maximal run: Campen 2008 defines no minimum length, R3-A7.3; the 2-residue run 87–88 is dropped by a MobiDB-lite-style minimum of 20) — the NAC core (≈61–95) is predicted ordered.
- `new string('E', 30)` produces an interior disorder score of about `0.866`, which is above the default `0.542` cutoff.

## 8. References

1. Campen A., et al. (2008). "TOP-IDP-Scale: A New Amino Acid Scale Measuring Propensity for Intrinsic Disorder." Protein and Peptide Letters 15(9):956-963.
2. Dunker A. K., et al. (2001). "Intrinsically disordered protein." Journal of Molecular Graphics and Modelling 19(1):26-59.
3. Kyte J., Doolittle R. F. (1982). "A simple method for displaying the hydropathic character of a protein." Journal of Molecular Biology 157(1):105-132.
4. Uversky V. N., Gillespie J. R., Fink A. L. (2000). "Why are 'natively unfolded' proteins unstructured under physiologic conditions?" Proteins 41(3):415-427.
5. [DisorderPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs)
6. [DisorderPredictor_DisorderPrediction_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_DisorderPrediction_Tests.cs)
7. [DisorderPredictor_DisorderedRegion_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/DisorderPredictor_DisorderedRegion_Tests.cs)

## EFoldMine, PSIPRED single sequence, DisoMine and DISOPRED 3.1 (audit R6-A7, A7.2)

| Method | Entry points | Reference | Data |
|---|---|---|---|
| EFoldMine (Raimondi 2017) | `DisorderPredictor.PredictEFoldMine`, `EFoldMineThreshold` (0.169) | b2bTools 3.0.9 wheel, `EFoldMine/Predictor.py` + sklearn 1.0.2 `SVC` (RBF, gamma 0.04, 2186 support vectors) | bundled (GPL-3 notice) |
| PSIPRED 4.1 (Jones 1999; Buchan & Jones 2019) | `PredictPsipred`, `PredictPsipredFirstPass`, `PsipredNetworks.LoadFromDirectory` | `seq2mtx`, `psipred`, `psipass2` compiled from github.com/psipred/psipred | caller-supplied (`SEQERON_PSIPRED_DATA`) |
| DisoMine (Orlando 2022) | `PredictDisoMine` (sequence + `PsipredNetworks` or `PsipredResult`) | b2bTools 3.0.9 `DisoMine/Predictor.py`, GRU `gru1` (54 -> 30 bidirectional, max-pool 2, 30-30-1) | bundled GRU (GPL-3 notice) + caller-supplied PSIPRED |
| DISOPRED 3.1 (Jones & Cozzetto 2015) | `PredictDisopred3`, `Disopred3Profile.Parse` / `FromSequence`, `Disopred3Data.Load` | `disopred2`, `diso_neu_net`, `diso_neighb`, `combine`, `svm-predict`, `run_disopred.pl` of github.com/psipred/disopred | caller-supplied (`SEQERON_DISOPRED_DATA`, `SEQERON_DISOPRED_LIB`; restricted licence) |

**DisoMine** builds for every residue a vector of 54 values, the window offsets -4..4 (zero padded) of DynaMine backbone (9), PSIPRED C / H / E (27), EFoldMine (9) and DynaMine side chain (9), runs the bidirectional GRU (stored initial state) over the sequence, max-pools adjacent pairs of the 60 outputs, applies the 30-30-1 head and a sigmoid, and clips to [0, 1]; at least 20 letters. **EFoldMine** windows the DynaMine tracks (backbone shifted so that its maximum is 1, helix, sheet, coil, side chain) over +-2 residues with -1 padding, rounds each value to three decimals the way the wheel does (numpy `rint` for numpy floats, Python `round` for Python floats) and applies the SVC; the probability is class 1 of LIBSVM's `multiclass_probability` coupling (the sklearn `predict_proba`), not the plain Platt sigmoid.

**PSIPRED**: `seq2mtx` pseudo-profile (BLOSUM62 x 100, with the two cells C-C = 10 and X-X = 4 that differ from the canonical matrix), three first-pass networks (1215 locally connected ReLU units of fan-in 369, 40 hidden, 3 outputs) averaged with the weights `2 max + min - sum`, the result printed to three decimals and read back by `psipass2` (64 inputs, 25 hidden, 3 outputs) with its singleton filters; single-precision arithmetic as the C programs.

**DISOPRED 3.1** (`PredictDisopred3`): the DISOPRED2 N / middle / C-terminal linear window classifiers with the logistic output and the 15-wide filter, the window neural network (337 inputs, 55 hidden units), the nearest-neighbour search of the `dso_lib` library (7-residue profile windows, `sim / 14`), the combination network (60 inputs, 15 hidden), and the LIBSVM RBF protein-binding model on the scaled profile window, the region length / position and the composition; every stage reads the rounded text of the previous one, and the port rounds identically. The reference's own off-by-one in the DISOPRED2 profile reader, the always-zero composition inputs of the network, the use of the unsmoothed DISOPRED2 score by the combination network and the column 21 / lysine-before-isoleucine slips of the Perl feature builder are kept (documented in the remarks of `PredictDisopred3`) because the published weights were trained with them. Without PSI-BLAST the single-sequence `seq2mtx` profile is the input (`Disopred3Profile.FromSequence`), a degraded profile for a method trained on three-iteration PSI-BLAST profiles.

**Validation:** every method equals its reference programs run on the same inputs (EFoldMine 1e-9, DisoMine 5e-6, PSIPRED and DISOPRED text values exactly); see the DISORDER-PRED-001 Evidence. **Not obtainable (BLOCKED, with proof in the Evidence):** the DISOPRED `dso_lib` nearest-neighbour library (HTTP 503 at every reachable URL on 2026-12-30), so DISOPRED 3.1 is verified with synthetic and real trained weights but a synthetic library; the PSIPRED binaries shipped inside the b2bTools wheel were not run (compiled binaries are not executed or inspected), the oracle uses the public PSIPRED 4.1 source.

## MCP exposure

`PredictIupred2Long` is the MCP tool `predict_iupred2_long` (caller-supplied IUPred2A tables: `parametersDirectory` or `SEQERON_IUPRED2A_DATA`; option `newSmoothing`). Also exposed: `predict_iupred2_short`, `predict_iupred2_glob`, `predict_iupred3`, `predict_iupred3_glob`, `predict_iupred3_redox`, `predict_morfchibi` (`SEQERON_MC2_DATA`), `predict_disorder_metapredict` (`SEQERON_METAPREDICT_DATA`; options `version`, `normalized`), `predict_disorder_domains` (scores of any predictor, or a sequence through the metapredict network; options `disorderThreshold`, `minimumIdrSize`, `minimumFoldedDomain`, `gapClosure`), `predict_plddt` (`SEQERON_METAPREDICT_DATA`; options `version` V1/V2, `returnDecimals`, `asDisorderScore`, `plddtBase`, `plddtTop`, `normalized`, `roundValues`), `predict_globplot`, `predict_iupred1` (`SEQERON_IUPRED1_DATA`), `predict_disembl` (`SEQERON_DISEMBL_DATA`), `predict_mobidb_lite_consensus`, `predict_foldindex`, `predict_isunstruct`, `predict_metapredict_all`, `percent_disorder` (`mode`), `predict_disorder_metapredict_fasta`, `predict_plddt_fasta` (`fasta`, `invalidSequenceAction`).

Also exposed (A7.2): `predict_efoldmine`, `predict_psipred_single` (`psipredDirectory` or `SEQERON_PSIPRED_DATA`), `predict_disomine` (same directory) and `predict_disopred3` (`dataDirectory` / `SEQERON_DISOPRED_DATA`, `libraryDirectory` / `SEQERON_DISOPRED_LIB`).
