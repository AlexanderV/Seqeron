# Validation Report: MHC-NN-001 — MHCflurry Pan-Allele NN Binding Affinity

- **Validated:** 2026-12-23 (full review, B26 campaign; supersedes the 2026-06-25 report — an earlier PASS is not evidence)
- **Area:** Oncology
- **Canonical method(s):** `MhcflurryAffinityPredictor.EncodePeptide` / `EncodePseudosequence` / `GetPseudosequence` /
  `GetAllelePseudosequences` / `IsSupportedPeptide` / `ToIc50` / `LoadWeightPack` / `Network.ForwardRaw` /
  `Network.PredictIc50` / `PredictIc50(ensemble)` / `PredictIc50WithPseudosequence` / `PredictAndClassify`, chained into
  `OncologyAnalyzer.ClassifyBindingAffinity`.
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
