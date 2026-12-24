# Validation Report: MHC-NN-001 — MHCflurry Pan-Allele NN Binding Affinity

- **Validated:** 2026-12-23 (full review, B26 campaign; supersedes the 2026-06-25 report — an earlier PASS is not evidence)
- **Area:** Oncology
- **Canonical method(s):** `MhcflurryAffinityPredictor.EncodePeptide` / `EncodePseudosequence` / `GetPseudosequence` /
  `GetAllelePseudosequences` / `IsSupportedPeptide` / `ToIc50` / `LoadWeightPack` / `Network.ForwardRaw` /
  `Network.PredictIc50` / `PredictIc50(ensemble)` / `PredictIc50WithPseudosequence` / `PredictAndClassify`, chained into
  `OncologyAnalyzer.ClassifyBindingAffinity`; audit round 1 (A1-10, 2026-12-23): `LoadPercentRankTable` / `PredictPercentRank` /
  `TryPredictPercentRank` / `PredictIc50AndPercentRank` (MHCflurry `prediction_percentile`, delegating to `PercentRankTable`).
- **Stage A verdict:** ✅ PASS-WITH-NOTES (description correct; two statements of the old description were wrong or unproven — see F2, F7)
- **Stage B verdict:** ✅ PASS after fixes (F1, F3–F6 fixed in code; F2, F7 fixed in tests/docs)
- **State:** ✅ FIXED

## Authoritative sources opened this session

1. O'Donnell, Rubinsteyn, Laserson, "MHCflurry 2.0: Improved Pan-Allele Prediction of MHC Class I-Presented Peptides by
   Incorporating Antigen Processing", Cell Systems 11(1):42-48.e7 (2020), doi:10.1016/j.cels.2020.06.010 (and the 2018 paper,
   Cell Systems 7(1):129-132.e4).
2. MHCflurry source (Apache-2.0), PyPI sdists `mhcflurry-2.0.6` (sha256 `06f68b39…c741`), `2.1.5` (`7536096d…29ae`), `2.5.45`
   (`e747ece7…bbe6e`): `amino_acid.py`, `encodable_sequences.py`, `allele_encoding.py`, `regression_target.py`,
   `ensemble_centrality.py`, `class1_neural_network.py`, `class1_affinity_predictor.py`.
3. `models_class1_pan.selected.20200610.tar.bz2` (github.com/openvax/mhcflurry releases `pre-2.0`, 164 078 746 B, sha256
   `8ad0f8ca09945889a1772f482f01d0500b6a8e38142a1882d0280c6fbc1aac61`): `manifest.csv` with Keras `network_json` graphs, the ten
   `weights_*.npz`, `allele_sequences.csv`, `info.txt`.
4. A live `Class1AffinityPredictor` (mhcflurry 2.5.45, torch 2.16.0 CPU) on that archive (49 cases × 10 networks, input-contract probes).
5a. Audit round 1, A1-10 (percent rank): mhcflurry `percent_rank_transform.py` (2.0.6, 2.1.5, 2.5.45 alias, master), `histogram_percent_rank_transform.py`
   (2.5.45, master), `compact_percent_rank_transform.py` (master, not ported), `percentile_calibration.py` (2.5.45), `class1_affinity_predictor.py`
   (`percentile_ranks`, `percent_rank_calibrated_allele`, `predict_to_dataframe`, `calibrate_percentile_ranks`), the release's `percent_ranks.csv`
   (83 090 609 B, 6 417 allele columns) and a live `Class1AffinityPredictor` (2.5.45). Oracle: `tools/review/oracles/B26/mhc_percent_rank_oracle.py`.
5. `ProteinAligner.cs` (canonical BLOSUM62), `OncologyAnalyzer.ClassifyBindingAffinity`, `StatisticsHelper.Sigmoid`, the MHC-WEIGHTS-001
   TestSpec/Evidence (facts only).

Oracle: `tools/review/oracles/B26/mhc_nn_oracle.py` (independent numpy float64 forward pass over the release weights; sub-commands
`blosum`, `layout`, `transform`, `graph`, `predict [--mhcflurry]`, `table`, `pack`, `fixtures`).

## Stage A — Description

All checked against the sources above, cell by cell / number by number:

- **Alphabet and BLOSUM62.** Order `ACDEFGHIKLMNPQRSTVWYX`; the mhcflurry table equals the C# table 441/441 and the canonical
  `ProteinAligner` matrix 400/400 on the standard block (its X row/column differs: −2…0 / X,X = −1 vs MHCflurry 0 / X,X = +1, so X is not delegable).
- **Peptide layout.** `left_pad_centered_right_pad`, `max_length` 15: all lengths 5..15 verified (both parities of the centring); blocks never overlap.
- **Transform.** `to_ic50 = 50000^(1−x)` (no clip), `from_ic50` clipped to [0,1] (anchors 3343.701524882110 / 223.606797749979 / 14.953487812212 at x = 0.25 / 0.5 / 0.75).
- **Network.** Keras graphs of all ten members: tanh hidden, sigmoid output, Dropout(0.5) identity at inference, no batch-norm, no
  locally-connected/peptide-dense/allele-dense layers, `concatenate` merge; six feedforward, four with-skip-connections
  (`densenet_layers[-2:]`; output layer no skip).
- **Ensemble.** `predict_to_dataframe`: `exp(nanmean(log(ic50)))` = geometric mean = `to_ic50(mean raw output)`.
- **Input contract of the predictor.** Supported length (5, 15) — **not 8–15**; peptides must match `^[ACDEFGHIKLMNPQRSTVWY]+$` after upper-casing
  (X, `*`, B, space → `ValueError`; lower case accepted); alleles pass `normalize_allele_name`; unknown allele raises.
- **Pseudosequence table.** Bundled CSV == the release file (14993 rows, 11609 `HLA-`, 37 residues over `ACDEFGHIKLMNPQRSTVWXY`).

Stage A verdict: **PASS-WITH-NOTES** — formulas, constants, ordering, topology and ensemble semantics match the primary sources; the
notes are two defects in the *old description/evidence*: the geometric-mean combiner was claimed "verified via the duplicated-network identity" (that
identity holds for any mean, F2) and the supported length window/test path/source-version statements were imprecise (F7).

## Stage B — Implementation

Code path reviewed in full: `MhcflurryAffinityPredictor.cs` (constants, BLOSUM, table, encoders, `Network`, `DenseLayer`, loader, ensemble,
predict→classify), including thread-safety (`Lazy<>` ExecutionAndPublication; immutable networks; `DenseLayer.Apply` allocates its own
output), numerical robustness (tanh/sigmoid saturate; IC50 ∈ [1, 50000] for finite weights, so `ClassifyBindingAffinity` never rejects it),
and the strict `<` 50 / 500 nM classification (tested at the exact logit biases of the cutoffs ± 0.001).

### Independent numeric cross-check (49 cases)

Lengths 5..15, 18 alleles (HLA-A/B/C), 10 networks each (`mhc_nn_oracle.py predict --mhcflurry`): numpy float64 vs real mhcflurry 2.5.45 (torch float32):
worst relative difference **2.3e-7** (ensemble), **1.4e-6** (single network). C# with the full 80 MB pack (all ten networks, four skip) vs numpy float64:
**3.6e-15** (ensemble) / 4.9e-15 (per network); vs real mhcflurry **2.3e-7** / 1.4e-6. Selected rows (ensemble nM, numpy / mhcflurry):
SIINFEKL A*02:01 11927.160413 / 11927.158942; GILGFVFTL A*02:01 19.955122 / 19.955126; GILGF (5-mer) 22484.252323 / 22484.252412;
GILGFVFTLTVPSER (15-mer) 32468.766308 / 32468.766330; CTELKLSDY A*01:01 64.027306 / 64.027310; full table in the Evidence file.

### Percent rank (A1-10) — oracle cross-check

`tools/review/oracles/B26/mhc_percent_rank_oracle.py` (numpy only; `python3 -I … synthetic [--mhcflurry]`, `real --models DIR [--mhcflurry]`):
the numpy transform equals mhcflurry 2.5.45 on 5 825 alleles × 357 values (2 079 525 values, worst difference 0), `Class1AffinityPredictor.percentile_ranks`
on 80 HLA alleles × 200 values (0) and on the 94 synthetic probes (0). `prediction_percentile` of the real 10-network ensemble (`predict_to_dataframe`):
SIINFEKL/HLA-A\*02:01 6.296000000000002 (11927.158942 nM), GILGFVFTL 0.09700000000000007, NLVPMVATV 0.06075000000000004, ELAGIGILTV 0.5357499999999995,
SIINFEKL/HLA-B\*07:02 23.987000000000002, GILGF 15.249750000000002, GILGFVFTLTVPSER 71.24887500000001, FLRGRAYGL/B\*08:01 0.004625, YFYFYFYFY/B\*40:01
18.679374999999997, SIINFEKL/HLA-A\*24:02 (donor A\*24:01) 9.652375; numpy float64 and float32 IC50s give the same bin because every case is
≥ 1.06e-3 relative from an edge (200 × the 5e-6 tolerance). All ten are asserted by the `[Explicit]` test (`SEQERON_MHCFLURRY_WEIGHT_PACK`,
`SEQERON_MHCFLURRY_PERCENT_RANKS`); the 83 MB CSV is data and is not committed (README data rule 5).

Stage B (percent rank): the only implementation of the transform is `PercentRankTable` (MHC-WEIGHTS-001), checked against the source — left-insertion binary
search, `min(., 100)`, NaN → NaN, ordinal-first donor (the 2.5.45 `sorted` rule; no ambiguity in the 20200610 release: 0 pseudosequence groups
with more than one column), thread-safe cache. This unit therefore adds only entry points. Gaps in `PercentRankTable.Read` found by review are
requests to its owner (not edited here; see the TestSpec notes): CDF not validated beyond finiteness (a probe run accepted a CDF 80 → 30, −5 and 1000; mhcflurry's `from_dict` — JSON path — checks monotone with a 1e-10 tolerance, its CSV path `from_series` does not validate either, so this is hardening),
edges required strictly increasing (numpy allows equal), empty `bin` cells not required to be exactly the first/last row, quoted fields, no mhcflurry
alias renaming (9 HLA columns, e.g. `HLA-C*02:01` ranks with `C*02:02` in mhcflurry: 27.52 vs 16.97 at 20 000 nM).
Verification of these gaps: (a) accepted and (b) rejected, (d) quoted header rejected — by a temporary probe test run against the built code (deleted afterwards); (c) by code reading only (`ParseRow` rejects an empty `bin` cell only before the first edge; `ValidateShape` counts rows) — the probe variant that tried it was rejected for an unrelated decreasing edge, so (c) is **not demonstrated by a run**.
The compact / JSON transform (`percent_ranks.json`, `CompactPercentRankTransform`, release 2.3.0 with 39-residue pseudosequences) is a different
model family (pack v2) and is not read here.

### Findings and fixes

| ID | Defect | Source / evidence | Fix | Tests |
|----|--------|-------------------|-----|-------|
| F1 | Prediction entry points scored peptides with non-standard residues (`SIINFEKLX`, `SIINFEK*`, `BIINFEKL`, `SIIN FEKL`) through the X fallback and returned an IC50; the reference rejects them | `class1_affinity_predictor.predict_to_dataframe` regex `^[ACDEFGHIKLMNPQRSTVWY]+$`; live 2.5.45: `ValueError` / `NaN` | `PredictIc50*`, `Network.PredictIc50`, `PredictAndClassify` throw `ArgumentException` (length → `ArgumentOutOfRangeException` first); new public `IsSupportedPeptide`; `EncodePeptide` unchanged (lenient) | `PredictIc50_NonStandardResidue_IsRejectedLikeMhcflurry`, `IsSupportedPeptide_*`, `PredictIc50_LowerCasePeptide_EqualsUpperCase`, `PredictIc50_LengthOutsideWindow_*`; fuzz tests updated |
| F2 | The geometric-mean claim was "proven" with identical networks (true for any mean) | `ensemble_centrality` + `predict_to_dataframe` | test gap closed with a distinct-network ensemble | `PredictIc50_TwoDistinctNetworks_IsGeometricMeanNotArithmeticMean` (4 cases) |
| F3 | `LoadWeightPack`: `reader.Read(...)==4` fails on short reads (gzip, sockets); `inDim*outDim` int overflow; arrays allocated from untrusted header values before truncation is noticed; NaN/∞ accepted; layer chain only checked at predict time | review; reproduced with a 1-byte-per-read stream | exact reads (`ReadExactly`), dimension caps (2^20 / 2^28 kernel), chunked bounded reads, chain validated before data, finite weights, trailing bytes tolerated (MHC-WEIGHTS-001 trailer) | 13 loader tests (truncation at 22 offsets, absurd dimensions with bounded allocation, chain mismatches for both topologies, NaN/∞, big-endian, version/count/topology, short reads + gzip, trailing bytes, stream left open) |
| F4 | Private 21×21 BLOSUM62 literal duplicated the canonical matrix (DUP_MAP A19-12) | `ProteinAligner` 400/400 identical | 20×20 block read from `ProteinAligner.Score`; X row/column MHCflurry's own | `EncodePseudosequence_EveryResidue_EqualsMhcflurryBlosum62Row`, `Blosum62_StandardBlock_IsProteinAlignersMatrix_XRowIsMhcflurrys` |
| F5 | `GetAllelePseudosequences()` returned the cached mutable `Dictionary` (castable and mutable) | review | wrapped in `ReadOnlyDictionary` | `GetAllelePseudosequences_IsOneSharedReadOnlyInstance_AcrossThreads` |
| F6 | A pseudosequence of any width/letters was accepted until the forward pass (wrong letters silently became X) | `allele_encoding.py`: 37 residues | `Network.PredictIc50` / `PredictIc50WithPseudosequence` validate 37 residues over `ACDEFGHIKLMNPQRSTVWYX` | `PredictIc50WithPseudosequence_MalformedPseudosequence_Throws`, fuzz tests |
| F7 | Documentation: test header said ONCO-MHC-001, TestSpec test path wrong (`tests/.../MhcflurryAffinityPredictor_PredictIc50_Tests.cs` vs `Unit/Oncology/`), Evidence cited only 2.1.5, "verified via duplicated-network identity" | review | headers, TestSpec, Evidence, algorithm doc, this report corrected | — |
| WP6-F1 | A1-10: MHCflurry's `prediction_percentile` (percent rank of the ensemble IC50) could not be obtained through the weight-pack path: `ClassifyBindingRank` said the %Rank "is caller-supplied", and `PercentRankTable` (MHC-WEIGHTS-001) had no entry point with the bundled pseudosequence table / the `MhcflurryAffinityPredictor` ensemble | `percent_rank_transform.py` / `histogram_percent_rank_transform.py`: `cdf[numpy.searchsorted(bin_edges, x)]`, `min(., 100)`, NaN → NaN; `predict_to_dataframe` ranks the ensemble value; `percentile_ranks` donor rule; release `percent_ranks.csv`; oracle numbers below | `LoadPercentRankTable(Stream)`, `PredictPercentRank`, `TryPredictPercentRank`, `PredictIc50AndPercentRank` delegate to `PercentRankTable` (no second transform type, README rule 3); XML docs with sources; `ClassifyBindingAffinity` / `ClassifyBindingRank` docs updated (the thresholds stay the caller's) | percent-rank region of `MhcflurryAffinityPredictor_PredictIc50_Tests` (see the count in the verdict), `[Explicit]` real-ensemble cases extended with the 10 `prediction_percentile` values |
| WP6-F2 | Description detail (Stage A): the auditor's "above the last edge the transform reads `cdf[-1] = 100`" is imprecise — `searchsorted` returns at most `len(edges)` = `cdf[-2]` (the full cumulative sum, 100 up to float noise); `cdf[-1]` is an unreachable sentinel; at exactly the last edge the value before the last bin is returned. And the class is `PercentRankTransform` in 2.0.6/2.1.5, `HistogramPercentRankTransform` (`histogram_percent_rank_transform.py`) from 2.5.x | numpy semantics + both source layouts; live probes (HLA-A*02:01 100.00000000000001 clipped, HLA-B*07:02 99.99999999999996 kept) | documented in the Evidence (items 17-24), TestSpec; tests pin 85 at the last edge / 100 above for A*02:01 and the stored-below-100 tail for C*07:02 | `PredictPercentRank_LastEdge_IsTheCdfBeforeTheLastBin_AndTheTailIsClippedOnlyFromAbove` |

Verification items without a finding: amino-acid order/BLOSUM (441/441), layout 5..15, `to_ic50`/`from_ic50`, ensemble centrality, `make_network` wiring
(graphs of all ten members), allele table (sha256), thread-safety (parallel prediction test), numerical robustness (saturated activations), strict `<` 50/500.
Allele-name normalisation is deliberately not implemented here: `normalize_allele_name` is owned by MHC-WEIGHTS-001
(`MhcflurryWeightPack.NormalizeAlleleName`).

### Behaviour change (documented)

Prediction entry points now throw `ArgumentException` for a peptide that contains a residue outside the 20 standard amino acids, and for a malformed
pseudosequence (previously these were scored through the X fallback). `EncodePeptide` / `EncodePseudosequence` are unchanged. This matches the reference
predictor (`ValueError`) and is documented in the XML docs, the Evidence and the TestSpec.

### Boundary (acceptable, documented)

The full 10-network ensemble (≈ 80 MB) is caller-supplied via `LoadWeightPack`. It was verified locally (see above) and an opt-in `[Explicit]` test
(`SEQERON_MHCFLURRY_WEIGHT_PACK`) repeats the ensemble check for anyone holding the pack. Pack v1 stores no activations: all ten 20200610 members use
tanh/sigmoid/Dropout(0.5), so none are needed.

## Verdict & follow-ups

✅ **FIXED.** Stage A PASS-WITH-NOTES, Stage B PASS after fixes F1–F7. Targeted tier (all tiers: unit, fuzzing, properties, metamorphic, combinatorial, algebraic; filter `Mhc|Neoantigen|Immune|Mhcflurry|ToIc50`): 440 → 564 test cases, 0 failed; `MhcflurryAffinityPredictor_PredictIc50_Tests` 28 → 152 (+9 opt-in `[Explicit]`), `OncologyMhcNnFuzzTests` 19 → 19 (three tests renamed/rewritten for the F1 contract).
Follow-ups for other owners: MHC-WEIGHTS-001 may delegate its `TryNormalizePeptide` to `MhcflurryAffinityPredictor.IsSupportedPeptide`.

## Audit round 1 (A1-10, percent rank) — status at pause (2026-12-23)

State: **implemented and building; targeted-tier run of the final tree NOT obtained** (the shared build/test mutex was held by a long
WP2 run for > 50 min and the owner paused the batch). Evidence of correctness available instead: the oracle (`mhc_percent_rank_oracle.py`)
against mhcflurry 2.5.45 (difference 0 on 2 079 525 + 16 000 + 94 values), a successful Debug build of the test project with all 86 new cases
(0 errors in the files of this unit; one error in another agent's `ImmuneAnalyzer_NnlsReference_Tests.cs` appeared in an earlier build and was gone in the next).
New cases (counted from the source): 86 in `MhcflurryAffinityPredictor_PredictIc50_Tests` (152 → 238), `[Explicit]` 9 → 10. Targeted-tier counts before/after
(filter `Mhc|Neoantigen|Mhcflurry|ToIc50`): not measured in this session; the previous report's 564 (filter incl. `Immune`) is the last known figure.
A temporary probe test of `PercentRankTable.Read` ran once inside another agent's run (its output is quoted above) and was deleted afterwards.
Not done / for the next session: run the targeted tier once and record the counts; the requests (a)-(e) to the owner of `PercentRankTable.cs`.
