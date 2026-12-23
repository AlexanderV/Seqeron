# Test Specification: MHC-NN-001

**Test Unit ID:** MHC-NN-001
**Area:** Oncology
**Algorithm:** MHCflurry Pan-Allele NN Binding Affinity
**Status:** ☑ Validated (Stage A ✅ PASS-WITH-NOTES / Stage B ✅ PASS after fixes / FIXED) — 2026-12-23
**Last Updated:** 2026-12-23

> Re-reviewed end to end in the B26 full-review campaign (2026-12-23) against the MHCflurry source (2.0.6,
> 2.1.5 and 2.5.45 sdists), the real `models_class1_pan.selected.20200610` archive (all ten networks, Keras
> graphs, weights, `allele_sequences.csv`) and an independent numpy float64 oracle
> (`tools/review/oracles/B26/mhc_nn_oracle.py`) that was itself cross-checked against the real
> `Class1AffinityPredictor` (mhcflurry 2.5.45, torch backend). An earlier PASS (2026-06-25) is not evidence.
> See `docs/Validation/reports/MHC-NN-001.md` and the "MHC-NN-001 review 2026-12-23" parts of
> `docs/Evidence/ONCO-MHC-001-Evidence.md`.

---

## 1. Evidence Summary

| # | Source |
|---|--------|
| 1 | O'Donnell et al. (2018) "MHCflurry", Cell Systems 7(1):129-132.e4 |
| 2 | O'Donnell, Rubinsteyn, Laserson (2020) "MHCflurry 2.0", Cell Systems 11(1):42-48.e7, doi:10.1016/j.cels.2020.06.010 |
| 3 | openvax/mhcflurry (Apache-2.0) 2.0.6 / 2.1.5 / 2.5.45 sdists (PyPI): `amino_acid.py`, `encodable_sequences.py`, `allele_encoding.py`, `regression_target.py`, `ensemble_centrality.py`, `class1_neural_network.py` (`make_network`, `predict`, `supported_peptide_lengths`), `class1_affinity_predictor.py` (`predict_to_dataframe`, `supported_peptide_lengths`) |
| 4 | `models_class1_pan.selected.20200610.tar.bz2` (github.com/openvax/mhcflurry releases `pre-2.0`, sha256 `8ad0f8ca...c1aac61`): `manifest.csv` + Keras `network_json` graphs, ten `weights_*.npz`, `allele_sequences.csv` |
| 5 | Live `Class1AffinityPredictor.predict` (mhcflurry 2.5.45, torch 2.16 CPU) on the release above: 49 (peptide, allele) pairs × 10 networks, plus the input-contract probes of §3 |

## 2. Canonical Method(s)

`EncodePeptide`, `EncodePseudosequence`, `GetPseudosequence`, `GetAllelePseudosequences`, `IsSupportedPeptide`,
`ToIc50`, `LoadWeightPack`, `Network.ForwardRaw`, `Network.PredictIc50`, `PredictIc50(ensemble)`,
`PredictIc50WithPseudosequence`, `PredictAndClassify`.

- **Source file:** `src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/MhcflurryAffinityPredictor.cs`
- **Test fixture:** `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/MhcflurryAffinityPredictor_PredictIc50_Tests.cs`
  (152 test cases — 28 before the 2026-12-23 review — plus 9 opt-in `[Explicit]` real-ensemble cases: unit, 49-case oracle parity, input contract, loader robustness, thresholds, concurrency)
- **Other tiers:** `Fuzzing/OncologyMhcNnFuzzTests.cs` (19), `Properties/OncologyProperties.cs` (MHC-NN-001 region, 3),
  `Metamorphic/OncologyMetamorphicTests.cs` (MHC-NN-001 region, 2), `Combinatorial/OncologyCombinatorialTests.cs`
  (MHC-NN-001 region, 25), `Algebraic/OncologyAlgebraicTests.cs` (`ToIc50`, 3)

## 3. Contract / Invariants

- R: `IC50 = 50000^(1−x)` (`regression_target.to_ic50`, no clip), strictly decreasing, `from_ic50` is its inverse (clipped to [0,1]).
- R: amino-acid order `ACDEFGHIKLMNPQRSTVWYX`; BLOSUM62 table = `amino_acid.py` cell by cell (441/441); its 20×20 standard
  block is the canonical `ProteinAligner` matrix (400/400), the X row/column is MHCflurry's own (zero, X,X = 1).
- R: peptide encoding `left_pad_centered_right_pad`, `max_length` 15: 945 values; layout verified for **every** length 5..15
  (left block, centre block at `15 + floor((15−len)/2)`, right block, X elsewhere); allele 37×21 = 777; network input 1722.
- R: network = dense layers, hidden `tanh`, output `sigmoid`, dropout (0.5 in all ten members) is the identity at inference,
  no batch-norm / locally-connected / peptide- or allele-dense layers; `feedforward` and `with-skip-connections`
  (`densenet_layers[-2:]` concat; the output layer has no skip) — wiring verified from the real Keras graphs of all ten members.
- R: ensemble = `exp(mean(log(ic50_i)))` (`predict_to_dataframe` + `ensemble_centrality` `mean` in log space) =
  `to_ic50(mean(raw outputs))`; proven with **two distinct networks** (the arithmetic mean differs by > 40 %).
- R (input contract, as `Class1AffinityPredictor.predict(throw=True)`): prediction entry points accept a peptide of
  **5–15 standard residues** (`^[ACDEFGHIKLMNPQRSTVWY]+$` after upper-casing; lower case accepted and identical to upper case) and
  a 37-residue pseudosequence over `ACDEFGHIKLMNPQRSTVWYX`; length outside [5,15] → `ArgumentOutOfRangeException`; a non-standard
  residue (`X`, `*`, `B`, space, digit, non-ASCII) → `ArgumentException` (the reference raises `ValueError`; `NaN` with
  `throw=False`). The bare `EncodePeptide` / `EncodePseudosequence` stay lenient (`allow_unsupported_amino_acids=True`: unknown → X).
- R: allele lookup is an exact key into the bundled table (14993 rows, 11609 `HLA-`, file identical to the release's
  `allele_sequences.csv`); `normalize_allele_name` (`HLA-A0201`, `A*02:01`, `HLA-A*02:01:01` → `HLA-A*02:01`) belongs to the
  MHC-WEIGHTS-001 entry point (`MhcflurryWeightPack.NormalizeAlleleName`), not here.
- R (loader): `LoadWeightPack` rejects with `InvalidDataException` — bad magic/version, non-positive counts, unknown topology,
  fewer than two layers, dimensions outside [1, 2^20] (or kernel > 2^28 values), layer chains inconsistent with the topology
  (feedforward `in_i = out_{i−1}`; skip `in_1 = 1722+out_0`, `in_i = out_{i−2}+out_{i−1}`, output `in = out_last`), first layer ≠ 1722,
  final layer ≠ 1 unit, non-finite weights, any truncation; allocations are bounded by the bytes actually present; short reads
  (gzip / network streams) work; trailing bytes after the last network are ignored (MHC-WEIGHTS-001 checksum trailer).
- R (classification): `PredictAndClassify` = `predict → OncologyAnalyzer.ClassifyBindingAffinity`, strict `<` 50 / 500 nM; the IC50 is
  always inside [1, 50000] nM for finite weights.
- D: deterministic; the networks and the pseudosequence table are immutable (read-only dictionary), so concurrent use is safe.

## 4. Cross-check / Differential Oracle

- **Reference:** mhcflurry (`models_class1_pan` 20200610). Embedded fixture `mhcflurry_single_net.bin` = member
  `PAN-CLASS1-1-3ed9fb2d2dcc9803` (feedforward [512,512]); embedded `mhcflurry_skip_net.bin` = a tiny synthetic skip pack
  (independent numpy raw output 0.501112284692050 → 220.931890989 nM).
- **Numbers (49 cases, lengths 5..15, 18 alleles, 10 networks each; `mhc_nn_oracle.py predict --mhcflurry`):** independent numpy
  float64 vs real mhcflurry 2.5.45 — worst relative difference **2.3e-7** (ensemble) / **1.4e-6** (single network, float32 noise).
  The C# port over the same weights (full 80 MB pack, all ten networks, loaded locally) — vs numpy float64 **3.6e-15** (ensemble)
  / 4.9e-15 (per network); vs real mhcflurry 2.3e-7 / 1.4e-6.
- **Locked in CI:** 49 single-network cases (numpy float64 at 1e-9 relative, real mhcflurry model at 5e-6), the two-distinct-network
  geometric-mean cases (SIINFEKL/A*02:01: single 11483.195200734, skip 220.931890989, geometric 1592.797548432, arithmetic
  5852.063545861; GILGFVFTL/A*02:01 65.002151210 vs 120.037090136; NLVPMVATV/A*02:01 62.240954714 vs 119.186182852;
  SIINFEKL/B*07:02 2523.378460593 vs 14525.826053128), BLOSUM62 441 cells, layouts for lengths 5..15, pseudosequence table sha256.
  The full 10-network ensemble check is an opt-in `[Explicit]` test (`SEQERON_MHCFLURRY_WEIGHT_PACK`).

## 5. Validation Checklist

- [x] Stage A: sources retrieved this session (2.0.6 / 2.1.5 / 2.5.45 sdists, real model archive); formulas, constants, ordering, ensemble, topology and the predictor's input contract confirmed.
- [x] Stage B: implementation reviewed; findings F1–F7 (see the validation report) fixed with sourced tests.
- [x] Targeted tier green (all tiers for the MHC-NN-001 methods).
- [x] Full unfiltered run is the lead's responsibility (B26 batch run).

## 6. Notes

- **Behaviour change (documented):** prediction entry points now reject peptides with non-standard residues (`ArgumentException`),
  as the reference predictor does; before, they were scored through the X fallback. `EncodePeptide` itself is unchanged.
- `Network.PredictIc50`, `PredictIc50WithPseudosequence` additionally validate the pseudosequence (37 residues of the 21-letter alphabet).
- `GetAllelePseudosequences()` now returns a genuinely read-only dictionary.
- Documented boundary: the full 10-network ensemble is caller-supplied via `LoadWeightPack` (≈ 80 MB, not embedded). Single-member
  parity, skip-topology parity with real weights (local), and the geometric-mean combiner with distinct networks are verified.
- Supported peptide length for this release is 5–15 (verified live: `supported_peptide_lengths == (5, 15)`), not 8–15.
