# MHCflurry Model-Directory Conversion, Percent Rank and Presentation Combiner

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology / Neoantigen prediction (MHC binding inputs) |
| Test Unit ID | MHC-WEIGHTS-001 |
| Related Projects | Seqeron.Genomics.Oncology |
| Implementation Status | Production (2020 pan-allele release); the 2.3.0 release, class II and the processing network are not implemented (5.3) |
| Last Reviewed | 2026-12-23 |

> Research-grade, alpha, not for clinical or diagnostic use. No trained weight is bundled: the caller supplies the released model directory.

## 1. Overview

This unit turns a released **MHCflurry 2.0 class-I pan-allele model directory** (`models_class1_pan.selected.20200610`: `manifest.csv`, one NumPy `weights_<model>.npz` per model, `allele_sequences.csv`, `percent_ranks.csv`, `info.txt`) into the compact `MHCF` v1 weight pack that the existing forward pass (`MhcflurryAffinityPredictor`) loads, and wraps that forward pass with the reference's input handling: peptide validation, HLA allele-name normalisation, pseudosequence lookup, the ensemble geometric mean and the per-allele **percent rank** [1][2]. It also provides the logistic *presentation combiner* of MHCflurry's presentation predictor [2]. The reader needs neither TensorFlow, torch nor pickle; it is specification-driven (NumPy file format, the `make_network` architecture, the histogram CDF) and exact on float32 weights, so the converted ensemble reproduces the reference tool to ~1e-6 relative on the real release (5.2). Every architecture the pack cannot represent is refused by name instead of being silently mis-converted.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

MHCflurry 2.0 predicts peptide-MHC class I binding affinity with an ensemble of feed-forward networks that take the peptide (BLOSUM62, 15 positions left/centre/right padded, 945 values) concatenated with a 37-residue allele pseudosequence (BLOSUM62, 777 values) and output a sigmoid in [0,1] [1][2]. The released 2020 pan model stores the allele embedding as an array that was cleared before saving, so `array_0` of each `.npz` has shape `(0, 777)`, followed by a Keras `Dense` kernel `(in, out)` and bias `(out)` per layer [2][3]. NumPy stores every array as a `.npy` member of a zip; the format is public [4]. Binding affinity is reported as IC50 (nM) and as a percent rank against the IC50s of random peptides for the same allele [1][2].

### 2.2 Core Model

1. **`.npy` / `.npz` format** [4]: magic `\x93NUMPY`, version 1.0 (2-byte header length) or 2.0/3.0 (4-byte), a Python dict `{'descr': '<f4', 'fortran_order': False, 'shape': (...), }`, then the C-order payload. `numpy.savez` writes `array_0 .. array_N` (MHCflurry reads `array_%d` for `range(n)`) [2].
2. **Architecture** (`make_network`) [2]: `concat(peptide 945, allele 777) = 1722` inputs; hidden layers `tanh`; one `sigmoid` output; dropout is the identity at inference; `with-skip-connections`: hidden layer `i ≥ 1` receives `concat(last two tracked tensors)` (the merged input then each hidden activation), the output layer has no skip. Layer-shape rule: first input 1722; feedforward `in_i = out_{i-1}`; skip `in_1 = 1722 + out_0`, `in_i = out_{i-2} + out_{i-1}` (i ≥ 2); the output layer is `(out_last, 1)` (real release: `1978 = 1722 + 256`, `768 = 256 + 512`) [3].
3. **Output** [2]: `IC50 = 50000^(1 − y)`; ensemble = `exp(mean(ln IC50_i))` (geometric mean); `from_ic50(x) = clip(1 − ln(max(x, 1e-12)) / ln 50000, 0, 1)`.
4. **Percent rank** [2][3]: per allele `cdf = [0, 0, cumsum(hist·100/Σhist), 100]` over `bin_edges`; `percentile(x) = min(cdf[searchsorted_left(edges, x)], 100)`; the stored CDF may be `100.00000000000001`; NaN → NaN. `percent_ranks.csv` stores the vector with an empty `bin` cell for the first and last entries (index `[nan] + edges + [nan]`). An allele without its own column uses the allele with an identical pseudosequence (first in sorted order that has a column) [2].
5. **Peptide contract** [2]: upper-case, length 5..15, `^[ACDEFGHIKLMNPQRSTVWY]+$`, otherwise the reference returns NaN (`throw=False`) or raises (`throw=True`).
6. **Presentation combiner** [2][3]: `score = sigmoid(intercept + a·from_ic50(affinity) + p·processing)` with the `weights.csv` row `with_flanks` or `without_flanks`.
7. **Checksum** [5]: SHA-256 (FIPS 180-4), used for the pack trailer (ASM-04) and archive verification.

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | The pack trailer is the unit's own design: 36 bytes `"MHCS" ‖ SHA-256(body)` after the `MHCF` v1 body; `MhcflurryAffinityPredictor.LoadWeightPack` stops after the last network and ignores trailing bytes, so a trailered pack stays loadable by it (TestSpec ASM-1) | A reader that rejects trailing bytes cannot load a checksummed pack; write with `appendChecksum: false` |
| ASM-02 | `fortran_order=True` and big-endian arrays are rejected, not converted (released files are `<f4` C order; TestSpec ASM-2) | A differently written weights file is refused with `InvalidDataException` |
| ASM-03 | Allele-name normalisation covers HLA class I genes A, B, C, E, F, G only; mouse (`H-2-Kb`), class II and unparsable names return `null` (TestSpec ASM-3) | A non-HLA allele must be looked up by its exact key in `allele_sequences.csv` |
| ASM-04 | The IMGT alias table of `mhcgnomes` is **not** applied (`HLA-C*01:01` stays `HLA-C*01:01`, not `C*01:02`), so lookups are keyed on the weights' own `allele_sequences.csv` (TestSpec ASM-4) | Names whose alias differs from the spelling in the release resolve by the spelling given |
| ASM-05 | External real-weights tests locate the 2020 pan `models.combined` directory through `SEQERON_MHCFLURRY_PAN_DIR` (TestSpec ASM-5) | Unset: the five end-to-end tests report Inconclusive, never pass silently |
| ASM-06 | Optional hyperparameters that a manifest omits take MHCflurry's defaults (`activation=tanh`, `output_activation=sigmoid`, ...); `topology` and `layer_sizes` are required | A manifest that omits an inference-relevant key is read as the default architecture |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | `LoadWeightPack(WritePack(n))` reproduces every kernel/bias bit-exactly and every per-network IC50 | float32 values are written verbatim in little-endian order [2] |
| INV-02 | Layer-shape rule of 2.2 item 2 holds for every converted or written network | enforced by `CheckLayerShapes` before any byte is written [3] |
| INV-03 | `PercentRank(x)` is non-decreasing in `x`, within [0, 100], NaN iff `x` is NaN | CDF is cumulative and clipped at 100 [2] |
| INV-04 | `1 ≤ IC50 ≤ 50000`; the ensemble IC50 lies in `[min_i, max_i]` of the network IC50s and is invariant to network order | `50000^(1−y)` with `y ∈ [0,1]`; geometric mean [2] |
| INV-05 | Conversion is deterministic: the same directory gives identical bytes (manifest whitespace is irrelevant) | the pack is a pure function of the parsed models |
| INV-06 | An unsupported architecture or corrupt file never yields a pack: the exception precedes the first byte written | `ConvertModelDirectory` validates the whole directory in a first pass |
| INV-07 | Flipping any single bit of a checksummed pack makes `ValidatePack` return `IsValid = false` | SHA-256 collision resistance [5]; structural checks for the header |
| INV-08 | `NormalizeAlleleName` is idempotent on non-null results | outputs are canonical `HLA-X*NN[:NN]` |
| INV-09 | `TryNormalizePeptide` accepts exactly the peptides the reference predictor scores after upper-casing | S2 contract (2.2 item 5) |
| INV-10 | Presentation score ∈ (0,1) and strictly increasing in affinity score and in processing score | positive coefficients of both releases; `from_ic50` decreasing in IC50 [2][3] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `modelDirectory` | `string` | required | directory with `manifest.csv` and `weights_*.npz` (and, for `MhcflurryModelSet`, `allele_sequences.csv`, `percent_ranks.csv`) | must exist; allele column `pan-class1` |
| `destination` | `Stream` | required | receives the pack; need not be seekable | writable |
| `appendChecksum` | `bool` | `true` | append the 36-byte trailer | ASM-01 |
| `peptide` | `string` | required | peptide to score | 5..15 standard residues, case-insensitive |
| `allele` | `string` | required | allele name in any spelling | resolves in `allele_sequences.csv` after normalisation |
| `ic50Nm` | `double` | required | IC50 in nM for `Transform` / `FromIc50` | NaN allowed (NaN out) |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `ReadNpz` / `ReadNpy` | `IReadOnlyList<NpyArray>` / `NpyArray(int[] Shape, float[] Data)` | arrays in index order, C order |
| `ReadManifest` | `IReadOnlyList<ManifestEntry>` | `(ModelName, Allele, ConfigJson)` in file order |
| `ParseArchitecture` | `NetworkArchitecture(bool WithSkipConnections, IReadOnlyList<int> HiddenLayerSizes)` | validated architecture |
| `ReadModelDirectory` | `IReadOnlyList<PackNetwork>` | `(WithSkipConnections, IReadOnlyList<PackLayer(InDim, OutDim, Kernel, Bias)>)` per manifest row |
| `ConvertModelDirectory` | `PackSummary(NetworkCount, Bytes, BodySha256, ModelNames, Provenance)` | `Bytes` includes the trailer; `BodySha256` is the body digest only; `Provenance` is `info.txt` |
| `ValidatePack` | `PackValidation(IsValid, NetworkCount, HasChecksum, Error)` | never throws on corrupt content |
| `PercentRankTable.Transform` / `TryTransform` | `double` / `bool` | percentile in [0,100]; `KeyNotFoundException` / `false` when no column and no donor |
| `MhcflurryModelSet.Predict` / `TryPredict` | `MhcflurryPrediction(Ic50Nm, Percentile)` / `bool` | ensemble IC50 (nM) and percent rank |
| `FromIc50`, `PresentationScore` | `double` | 2.2 items 3 and 6 |

### 3.3 Preconditions and Validation

`ArgumentNullException` for a null argument; `ArgumentException` for an empty path, a non-writable destination, an empty network list, or (in `Predict`) a peptide outside the 5..15 / 20-residue contract. `InvalidDataException` = malformed or corrupt input (bad magic, object/Fortran/big-endian dtype, truncated payload, member-index gap, missing weights file, shape-rule violation, wrong CSV header, duplicate allele, 36- or 39-residue pseudosequence). `NotSupportedException` = well-formed but not representable in pack v1: every hyperparameter or `network_json` layer listed in 4.2, a manifest allele other than `pan-class1`, and the 2.3.0 release (message names "pack v2"). `DirectoryNotFoundException` / `FileNotFoundException` for a missing directory / `manifest.csv` / required file. In `MhcflurryModelSet`, `Predict` throws `KeyNotFoundException` for an allele with no pseudosequence or no percent-rank transform (reference `throw=True`); `TryPredict` returns `false` (reference `throw=False`).

## 4. Algorithm

### 4.1 High-Level Steps

1. Read `manifest.csv` (RFC 4180; header names `model_name,allele,config_json`, extra columns ignored); detect the 2.3.0 release by `percent_ranks.json` without `percent_ranks.csv`, a 39-residue pseudosequence row, or 2.3.0-shaped tensors; require allele `pan-class1`.
2. `ParseArchitecture` per row (4.2). First pass over the directory: read every `.npz`, drop the cleared `(0,777)` `array_0`, pair `(kernel, bias)` per `Dense` layer, enforce INV-02 and agreement with `layer_sizes`.
3. Second pass: stream each network to the destination in `MHCF` v1 layout (magic, int32 version 1, int32 count; per network int32 topology and layer count; per layer int32 `inDim`, `outDim`, row-major float32 kernel, float32 bias) while hashing; append the trailer when requested.
4. `MhcflurryModelSet.Load` builds the `MhcflurryAffinityPredictor.Network` objects from the same validated layers, reads the pseudosequence and percent-rank tables and predicts through `PredictIc50WithPseudosequence` (existing code, not re-implemented).

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

Refused with `NotSupportedException` naming the key (each case is an oracle row, TestSpec M7): `batch_normalization` true or a `BatchNormalization` layer; `activation` other than `tanh` (hyperparameters or `network_json`); `output_activation` other than `sigmoid`; `num_outputs` ≠ 1; `locally_connected_layers`, `peptide_dense_layer_sizes`, `allele_dense_layer_sizes` non-empty; `peptide_allele_merge_method` ≠ `concatenate` or a merge activation; `peptide_encoding.alignment_method` ≠ `left_pad_centered_right_pad`, `max_length` ≠ 15, `vector_encoding_name` ≠ `BLOSUM62`; `allele_amino_acid_encoding` ≠ `BLOSUM62`; `topology` other than `feedforward` / `with-skip-connections`; empty `layer_sizes`; any `network_json` layer class outside `InputLayer, Embedding, Flatten, Concatenate, Dense, Dropout` (e.g. `Conv1D`); a `Dense` whose `units` or `activation` disagree with the hyperparameters; `use_bias=false` [2]. The `NormalizeAlleleName` grammar is `(HLA-)?(A|B|C|Cw|E|F|G)\*?NN(:?NN[N])?(:NN[N])?(:NN[N])?` (case-insensitive), output `HLA-X*NN[:NN]`. The percentile donor is the ordinal-first allele with the same pseudosequence that has a column [2].

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `ConvertModelDirectory` | O(W) with W the total weights (two passes over the files) | O(largest model) | the real release (~80 MB pack) is never buffered; a hashing sink works |
| `PercentRankTable.Read` | O(E·A) for E edges, A alleles | O(E·A) doubles (~51 MB for 1000 × 6417) | streamed line by line |
| `Transform` | O(log E) | O(1) | donor resolution O(#alleles) once per allele, cached |
| `Predict` | forward pass of the ensemble | O(1) | existing predictor |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [MhcflurryWeightPack.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/MhcflurryWeightPack.cs), [MhcflurryWeightPack.Pack.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/MhcflurryWeightPack.Pack.cs), [MhcflurryWeightPack.Names.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/MhcflurryWeightPack.Names.cs), [PercentRankTable.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/PercentRankTable.cs), [MhcflurryModelSet.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/MhcflurryModelSet.cs)

- `MhcflurryWeightPack.ReadNpz / ReadNpy / ReadManifest / ParseArchitecture / ReadModelDirectory / ConvertModelDirectory / WritePack / ValidatePack / LoadWeightPack / ReadInfo / VerifyArchiveSha256`
- `MhcflurryWeightPack.ReadAlleleSequences / NormalizeAlleleName / TryNormalizePeptide / FromIc50 / PresentationScore / ReadPresentationWeights`
- `PercentRankTable.Read / Transform / TryTransform`, `MhcflurryModelSet.Load / Predict / TryPredict`
- The forward pass is `MhcflurryAffinityPredictor` ([MhcflurryAffinityPredictor.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/MhcflurryAffinityPredictor.cs)), unchanged.

### 5.2 Current Behavior

`LoadWeightPack` verifies the trailer (and the whole structure) before delegating; a non-seekable stream is buffered. File digests use `ChecksumVerifier` of the DATA-RESOURCES-001 layer ([Data_Resource_Providers.md](../Infrastructure/Data_Resource_Providers.md)); the streamed pack digest uses the BCL `IncrementalHash`. The converter hashes what it writes, so `BodySha256` of the real 2020 pan release equals the independently written reference pack (80,029,068 bytes, sha256 `23268304…56d3`). On the real release the end-to-end ensemble agrees with MHCflurry 2.5.45 within 1e-5 relative (7 alleles × 15 peptides) and the percentiles within 1e-9; the equal-pseudosequence fallback reproduces `HLA-A*24:02 → HLA-A*24:01`. These are the `RequiresExternalData` tests M26-M30 (Inconclusive without `SEQERON_MHCFLURRY_PAN_DIR`).

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- NumPy `.npy` v1/2/3 headers and `.npz` zip members, little-endian C-order float32 [4]
- `make_network` layer-shape rules for both topologies, `IC50 = 50000^(1-y)`, geometric-mean ensemble, `from_ic50` [2]
- Histogram percent rank `min(cdf[searchsorted_left(edges, x)], 100)` with the equal-pseudosequence fallback [2]
- Peptide contract (upper-case, 5..15, 20 standard residues) and HLA class-I name normalisation without aliases [2]
- Presentation logistic combiner [2][3]

**Intentionally simplified:**

- Allele-name normalisation: HLA A/B/C/E/F/G syntax only, no IMGT aliases, no catalogue check; **consequence:** `HLA-C*01:01` is not rewritten to `C*01:02` as `mhcgnomes` does, and mouse/class II names return `null` (ASM-03, ASM-04).
- Presentation: the logistic combiner only, with a caller-supplied processing score; **consequence:** no antigen-processing network and no presentation percentile.

**Not implemented:**

- The MHCflurry 2.3.0 weight release (torch `(out,in)` kernels, 39-residue pseudosequences, `percent_ranks.json` `compact-log-survival-linear-v1`): detected and refused as "pack v2"; **users should rely on:** the 2020 pan release, or the MHCflurry tool itself.
- The Conv1D antigen-processing network and its percentile (pack v2); class II prediction (MHCflurry has no class II predictor); allele-specific pre-2.0 releases (`NotSupportedException`).

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Pack checksum trailer | Assumption | own design (ASM-01); not part of any reference tool | accepted | backward compatible with `LoadWeightPack` |
| 2 | Percentile for an allele with a pseudosequence but no transform | Deviation | `Predict` throws `KeyNotFoundException` instead of returning IC50 with NaN percentile | accepted | `TryPredict` returns `false`; lead may prefer NaN (TestSpec §7.4) |
| 3 | `ModelSet` builds the networks directly instead of through a serialised pack | Assumption | none on values (same layers) | accepted | the bit-exact pack path is tested separately (INV-01) |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| `array_0` of shape `(0,777)` | accepted, dropped | cleared embedding of every released pan model [3] |
| IC50 exactly at the last bin edge | `cdf[len(edges)-1]` (not 100) | `searchsorted` left [2] |
| Stored CDF `100.00000000000001` | returned as 100 | clip at 100 [2] |
| NaN IC50 | NaN percentile | numpy propagation [2] |
| Lower-case peptide | accepted, upper-cased | `predict_to_dataframe` upper-cases first [2] |
| Duplicate hyperparameter sets, different weights | both kept in manifest order | real release has three `[1024,512]` models [3] |
| Bit flipped in a checksummed pack | `IsValid=false`, error mentions "checksum" | INV-07 |
| Unsupported architecture | `NotSupportedException` before any output byte | INV-06 |

### 6.2 Limitations

Only the 2020 pan class-I release is converted. Float32 torch inference of the reference and double arithmetic here differ by up to ~3e-6 relative per model (observed), hence the 1e-5 tolerance of the end-to-end tests. The trained weights carry their own licence terms (not stated by an opened source), so they are never committed; the committed test pack contains only random numbers from a seeded generator. Percentiles are only as good as the supplied `percent_ranks.csv`. Research use only: not validated for clinical or diagnostic decisions.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
// Convert the released 2020 pan directory to a checksummed pack and verify it.
using var pack = File.Create("pan.pack");
MhcflurryWeightPack.PackSummary summary =
    MhcflurryWeightPack.ConvertModelDirectory("models.combined", pack, appendChecksum: true);
pack.Position = 0;
bool ok = MhcflurryWeightPack.ValidatePack(pack).IsValid;

// Predict straight from the directory (peptide, allele in any spelling).
var set = MhcflurryModelSet.Load("models.combined");
MhcflurryPrediction p = set.Predict("SIINFEKL", "HLA-A0201");   // p.Ic50Nm, p.Percentile
double presentation = MhcflurryWeightPack.PresentationScore(
    p.Ic50Nm, processingScore: 0.26,
    MhcflurryWeightPack.ReadPresentationWeights(new StreamReader("weights.csv"), withFlanks: false));
```

**Numerical walk-through:** a one-hidden-unit network with an all-zero kernel, bias 0.5, output weight 2.0 and bias −0.25 gives `y = sigmoid(2·tanh(0.5) − 0.25) = 0.662450643704405` and `IC50 = 50000^(1−y) = 38.55975805300838 nM` for every peptide; `from_ic50(11927.16) = 1 − ln(11927.16)/ln(50000) = 0.13246157…`.

### 7.3 Related Tests, Evidence, or Documents

- Tests: `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/MhcflurryWeightPack_*_Tests.cs`, `MhcflurryModelSet_Predict_Tests.cs`, `PercentRankTable_Transform_Tests.cs`, helper `MhcflurryPackTestData.cs` — cover `INV-01` ... `INV-10`, `ASM-01` ... `ASM-05`
- Evidence: [MHC-WEIGHTS-001-Evidence.md](../../Evidence/MHC-WEIGHTS-001-Evidence.md); TestSpec: [MHC-WEIGHTS-001.md](../../../tests/TestSpecs/MHC-WEIGHTS-001.md)
- Oracle: `tools/review/oracles/B29/mhc_weights_oracle.py`
- Related algorithms: [MHC_Peptide_Binding_Classification.md](MHC_Peptide_Binding_Classification.md), [Neoantigen_Peptide_Generation.md](Neoantigen_Peptide_Generation.md), [Data_Resource_Providers.md](../Infrastructure/Data_Resource_Providers.md)

## 8. References

1. O'Donnell TJ, Rubinsteyn A, Laserson U. 2020. MHCflurry 2.0: Improved Pan-Allele Prediction of MHC Class I-Presented Peptides by Incorporating Antigen Processing. Cell Systems 11(1):42-48.e7. https://doi.org/10.1016/j.cels.2020.06.010
2. MHCflurry 2.0.6 / 2.5.45 source (Apache-2.0): `class1_affinity_predictor.py`, `class1_neural_network.py` (`make_network`), `encodable_sequences.py`, `regression_target.py`, `ensemble_centrality.py`, `histogram_percent_rank_transform.py`, `class1_presentation_predictor.py`, `common.py`. https://pypi.org/project/mhcflurry/
3. MHCflurry released archives `models_class1_pan.selected.20200610` (sha256 `8ad0f8ca09945889a1772f482f01d0500b6a8e38142a1882d0280c6fbc1aac61`) and `models_class1_presentation.20200611`; `downloads.yml`. https://github.com/openvax/mhcflurry/releases/download/pre-2.0/ and https://raw.githubusercontent.com/openvax/mhcflurry/master/mhcflurry/downloads.yml
4. NumPy. `.npy` / `.npz` file format (`numpy/lib/_format_impl.py`). https://raw.githubusercontent.com/numpy/numpy/main/numpy/lib/_format_impl.py
5. NIST. 2015. FIPS PUB 180-4, Secure Hash Standard (SHS). https://csrc.nist.gov/pubs/fips/180-4/upd1/final
