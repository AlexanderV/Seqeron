# Test Specification: MHC-WEIGHTS-001

**Test Unit ID:** MHC-WEIGHTS-001
**Area:** Oncology
**Algorithm:** MHCflurry model-directory reader / converter / validator: NumPy `.npz` reader, `manifest.csv` + `network_json` architecture validation, `MHCF` v1 weight-pack writer/reader/validator (with checksum), `percent_ranks.csv` percent-rank transform, allele-name normalisation, presentation combiner; entry point to `MhcflurryAffinityPredictor`
**Status:** ☐ In Progress (phase U3: spec only, no production code, no tests yet)
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

Research-grade, alpha, not for clinical or diagnostic use. Evidence: `docs/Evidence/MHC-WEIGHTS-001-Evidence.md` (S1..S7, the "Oracle probe results", "Stage A findings" A1..A18 and the "U2 addendum" U2-1..U2-8). Oracle: `tools/review/oracles/B29/mhc_weights_oracle.py` (run with mhcflurry 2.5.45, numpy 2.5.5, pandas 3.1.2, torch 2.16.0+cpu, Python 3.13.18).

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| S1 | O'Donnell, Rubinsteyn, Laserson (2020) MHCflurry 2.0, Cell Syst 11(1):42-48.e7 (abstract only opened) | 1 | https://doi.org/10.1016/j.cels.2020.06.010 | 2026-12-23 |
| S2 | MHCflurry 2.0.6 / 2.5.45 source (Apache-2.0): `class1_affinity_predictor.py`, `class1_neural_network.py` (`make_network`), `encodable_sequences.py`, `regression_target.py`, `ensemble_centrality.py`, `histogram_percent_rank_transform.py`, `class1_presentation_predictor.py`, `common.py` | 3 | https://pypi.org/project/mhcflurry/ | 2026-12-23 |
| S3 | MHCflurry `downloads.yml` + model-download documentation | 2/3 | https://raw.githubusercontent.com/openvax/mhcflurry/master/mhcflurry/downloads.yml | 2026-12-23 |
| S4 | Released 2020 archives `models_class1_pan.selected.20200610` (sha256 `8ad0f8ca...ac61`), `models_class1_presentation.20200611` (sha256 `6193efee...102e`) | 3 | https://github.com/openvax/mhcflurry/releases/download/pre-2.0/ | 2026-12-23 |
| S5 | 2.3.0 weight release 20260928 (torch layout; rejected by this unit) | 3 | https://github.com/openvax/mhcflurry/releases/download/2.3.0/ | 2026-12-23 |
| S6 | NumPy `.npy`/`.npz` format specification (`numpy/lib/_format_impl.py`) | 2 | https://raw.githubusercontent.com/numpy/numpy/main/numpy/lib/_format_impl.py | 2026-12-23 |
| O1 | Oracle run: real mhcflurry 2.5.45 on S4 (`mhc_weights_real_oracle.jsonl.gz`), names (`mhc_weights_allele_names_oracle.jsonl.gz`), synthetic pack + expectations from plain NumPy (`mhc_weights_synthetic_oracle.jsonl.gz`, `mhcflurry_tiny_pack.bin`, `mhcflurry_tiny_model_dir.zip`) | 3 (tool-generated truth) | `tools/review/oracles/B29/mhc_weights_oracle.py` | 2026-12-23 |
| S7 | FIPS 180-4 SHA-256 (checksum algorithm; known answer `sha256("abc") = ba7816bf...15ad`) | 2 | https://csrc.nist.gov/pubs/fips/180-4/upd1/final | 2026-12-23 |

### 1.2 Key Evidence Points

1. 2020 pan layout: `manifest.csv` (`model_name,allele,config_json`, allele `pan-class1`), `weights_<name>.npz` (uncompressed zip of `array_0..array_N` `.npy`, `<f4`, C order), `allele_sequences.csv` (37-residue pseudosequences), `percent_ranks.csv`; `array_0` = cleared embedding `(0,777)`, then Keras Dense kernel `(in,out)` + bias `(out)` per layer — S2 pt 2-4, S4 pt 1-2, S6.
2. `make_network`: peptide ‖ allele concatenation (945 + 777 = 1722), hidden `tanh`, output `sigmoid`, `with-skip-connections` hidden layer `i>=1` gets `concat(last two tracked)`, output layer has no skip; Dropout is identity at inference — S2 pt 5, S4 pt 3-4.
3. Output transform `IC50 = 50000^(1-y)`; ensemble = `exp(mean(log ic50_i))`; `from_ic50(x) = clip(1 - ln(max(x,1e-12))/ln(50000), 0, 1)` — S2 pt 7-8, 12.
4. Percent rank: `cdf = [0, 0, cumsum(hist*100/sum), 100]`, `transform(x) = min(cdf[searchsorted(edges, x)], 100)`, NaN -> NaN; equal-pseudosequence fallback — S2 pt 10-11, S4 pt 5, U2-1, U2-3.
5. Predictor input contract: length 5..15, upper-cased, `[ACDEFGHIKLMNPQRSTVWY]+` else NaN/ValueError — S2 pt 9, U2-2.
6. Presentation: `sigmoid(intercept + a*from_ic50(aff) + p*proc)` with `weights.csv` rows — S2 pt 12, S4 pt 6, U2-7.
7. Real-weights agreement of the existing `MHCF` layout: relative 6e-7 per model (A1..A18, U2-5, U2-8).

### 1.3 Documented Corner Cases

- Empty `(0,777)` embedding is valid, not an error (S2 corner 5, S4 pt 2).
- Stored CDF may be `100.00000000000001`; transform clips at 100; last edge 50000.0 does NOT necessarily give 100 (U2-1).
- Alleles without own percent-rank column use an allele with identical pseudosequence, else error/NaN (S2 pt 11, U2-3).
- Object-dtype `.npy` is a pickle; a safe reader refuses it (S6 pt 5).
- Duplicate hyperparameter sets with different weights are legitimate; order and count preserved (Evidence corner 8).

### 1.4 Known Failure Modes / Pitfalls

1. Silent mis-conversion of an unsupported architecture (batch norm, relu, locally connected, peptide/allele dense, merge != concatenate, other peptide encodings, 2.3.0 torch layout) — Stage A A2, A4, A6, A8, A10, A15.
2. `fortran_order=True` or big-endian arrays read as C order give wrong weights — S6 pt 4.
3. Treating lenient `EncodePeptide` (maps unknown to `X`) as the reference behaviour — oracle gives NaN (A11).
4. Applying IMGT aliases silently (`HLA-C*01:01 -> C*01:02`) changes the pseudosequence — O1 names.

---

## 2. Canonical Methods Under Test

Proposed public API of the NEW file `src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/MhcflurryWeightPack.cs` (namespace `Seqeron.Genomics.Oncology`; additive; `MhcflurryAffinityPredictor` is not modified; all XML docs carry the research-grade statement). Exceptions: `InvalidDataException` = malformed/corrupt input; `NotSupportedException` = well-formed but not representable in pack v1; `ArgumentNullException`/`ArgumentException` for argument errors.

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `static IReadOnlyList<NpyArray> ReadNpz(Stream npz)` ; `static NpyArray ReadNpy(Stream npy)` ; `sealed record NpyArray(int[] Shape, float[] Data)` | `MhcflurryWeightPack` | Canonical | NumPy reader without TensorFlow/torch/pickle; members `array_0..array_{n-1}` returned in index order; `<f4` C order only; `.npy` v1.0/2.0/3.0 headers (S6) |
| `static IReadOnlyList<ManifestEntry> ReadManifest(TextReader csv)` ; `sealed record ManifestEntry(string ModelName, string Allele, string ConfigJson)` | `MhcflurryWeightPack` | Canonical | RFC-4180 CSV (quoted fields with commas / doubled quotes); header `model_name,allele,config_json` required |
| `static NetworkArchitecture ParseArchitecture(string configJson)` ; `sealed record NetworkArchitecture(bool WithSkipConnections, IReadOnlyList<int> HiddenLayerSizes)` | `MhcflurryWeightPack` | Canonical | validates `hyperparameters` AND `network_json`; rejects every architecture the pack cannot represent |
| `static IReadOnlyList<PackNetwork> ReadModelDirectory(string modelDirectory)` ; `sealed record PackNetwork(bool WithSkipConnections, IReadOnlyList<PackLayer> Layers)` ; `sealed record PackLayer(int InDim, int OutDim, float[] Kernel, float[] Bias)` | `MhcflurryWeightPack` | Canonical | manifest + npz -> validated layers in manifest order, `array_0` dropped, shape rules of Section 3 |
| `static void WritePack(Stream destination, IReadOnlyList<PackNetwork> networks, bool appendChecksum = true)` ; `static PackSummary ConvertModelDirectory(string modelDirectory, Stream destination, bool appendChecksum = true)` | `MhcflurryWeightPack` | Canonical | `MHCF` v1 layout of `LoadWeightPack`; optional 36-byte trailer `"MHCS" ‖ SHA-256(body)` (ASM-1); `PackSummary(int NetworkCount, long Bytes, string BodySha256, IReadOnlyList<string> ModelNames)`; destination is not written when conversion throws |
| `static PackValidation ValidatePack(Stream pack)` ; `sealed record PackValidation(bool IsValid, int NetworkCount, bool HasChecksum, string? Error)` | `MhcflurryWeightPack` | Canonical | structural parse + checksum verification, never throws on corrupt content |
| `static IReadOnlyList<MhcflurryAffinityPredictor.Network> LoadWeightPack(Stream pack)` | `MhcflurryWeightPack` | Delegate | verifies the trailer if present, then delegates to `MhcflurryAffinityPredictor.LoadWeightPack` (smoke: 1-2 tests) |
| `static PercentRankTable PercentRankTable.Read(TextReader percentRanksCsv)` ; `double Transform(string allele, double ic50Nm)` ; `bool TryTransform(string allele, double ic50Nm, out double percentile)` ; `static double Transform(ReadOnlySpan<double> edges, ReadOnlySpan<double> cdf, double ic50Nm)` ; `IReadOnlyList<double> Edges` ; `IReadOnlyCollection<string> Alleles` | `PercentRankTable` | Canonical | `bin,<alleles>` CSV with empty first/last bin cell; CDF vector `[c0, c1..., c_last]` of length `edges+2`; `searchsorted` left; clip 100; NaN -> NaN |
| `static IReadOnlyDictionary<string,string> ReadAlleleSequences(TextReader csv)` | `MhcflurryWeightPack` | Canonical | `allele,sequence`; 37-residue check; duplicates rejected |
| `static string? NormalizeAlleleName(string raw)` | `MhcflurryWeightPack` | Canonical | HLA class I (A/B/C/E/F/G) mhcflurry-style normalisation without the IMGT alias table; null when unparsable or non-HLA (ASM-3, ASM-4) |
| `static bool TryNormalizePeptide(string peptide, out string normalized)` | `MhcflurryWeightPack` | Canonical | upper-case; length 5..15; `[ACDEFGHIKLMNPQRSTVWY]+` |
| `static MhcflurryModelSet MhcflurryModelSet.Load(string modelDirectory)` ; `MhcflurryPrediction Predict(string peptide, string allele)` ; `bool TryPredict(string peptide, string allele, out MhcflurryPrediction prediction)` ; `sealed record MhcflurryPrediction(double Ic50Nm, double Percentile)` | `MhcflurryModelSet` | Canonical | entry to `MhcflurryAffinityPredictor.PredictIc50WithPseudosequence` (existing code) with reference input validation, allele normalisation, pseudosequence from the directory's `allele_sequences.csv`, percentile with fallback; `Predict` throws `ArgumentException`/`KeyNotFoundException`, `TryPredict` returns false (oracle `throw=False` NaN) |
| `static double FromIc50(double ic50Nm)` ; `static double PresentationScore(double affinityIc50Nm, double processingScore, PresentationWeights w)` ; `static PresentationWeights ReadPresentationWeights(TextReader weightsCsv, bool withFlanks)` | `MhcflurryWeightPack` | Canonical | pure combiner (no processing network, see Section 7) |
| `MhcflurryAffinityPredictor.LoadWeightPack`, `.PredictIc50WithPseudosequence`, `.ToIc50`, `Network.ForwardRaw` | `MhcflurryAffinityPredictor` | Internal (B26, unchanged) | exercised through the pack round-trip (M13-M15) |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | `LoadWeightPack(WritePack(n))` reproduces every kernel/bias bit-exactly and every per-network IC50 | Yes | format spec (LoadWeightPack doc) + O1 |
| INV-2 | Pack layer-shape rule: first input = 1722; feedforward `in_i = out_{i-1}`; skip `in_1 = 1722+out_0`, `in_i = out_{i-2}+out_{i-1}` (i>=2); output layer `(out_last, 1)`; bias length = out | Yes | S4 pt 3-4, S2 pt 5 |
| INV-3 | `PercentRank(x)` is non-decreasing in x, within [0,100], NaN iff x is NaN | Yes | S2 pt 10 (CDF cumulative; clip 100) |
| INV-4 | `1 <= IC50 <= 50000` for every sigmoid output in [0,1]; ensemble IC50 lies in `[min_i, max_i]` of the network IC50s and is invariant to network order | Yes | S2 pt 7-8 (`50000^(1-y)`; geometric mean) |
| INV-5 | Conversion is deterministic: two conversions of the same directory give identical bytes | Yes | pure function of the inputs |
| INV-6 | An unsupported architecture or a corrupt file never yields a pack: the exception is raised before any byte is written to the destination | Yes | Stage A A2-A15 |
| INV-7 | Flipping any single bit of a checksummed pack makes `ValidatePack` return `IsValid=false` | Yes (sampled bit positions) | S7 SHA-256 collision resistance; ASM-1 design |
| INV-8 | `NormalizeAlleleName` is idempotent: `N(N(x)) = N(x)` for non-null results | Yes | O1 names (outputs are fixed points) |
| INV-9 | `TryNormalizePeptide` accepts exactly the peptides the reference predictor accepts after upper-casing (oracle `peptide_valid` / `affinity_invalid` rows) | Yes | S2 pt 9, U2-2 |
| INV-10 | Presentation score in (0,1); strictly increasing in affinity score and in processing score (positive coefficients of both releases) | Yes | S2 pt 12 (sigmoid of positive-coefficient linear form), S4 pt 6 weights |

---

## 4. Test Cases

Data (all embedded resources except the external directory; csproj `EmbeddedResource` entries to be added in U4): `TestData/Mhcflurry/mhcflurry_tiny_pack.bin` (69,112 B), `mhcflurry_tiny_model_dir.zip` (67,946 B, unzipped to a per-test temporary directory), `mhc_weights_synthetic_oracle.jsonl.gz` (7 KB), `mhc_weights_allele_names_oracle.jsonl.gz` (0.5 KB), `mhc_weights_real_oracle.jsonl.gz` (25 KB; the combiner rows `presentation*` need no model files, the `affinity`, `real_model`, `percent_*`, `meta` rows describe the external 2020 pan release). "synthetic" = a 3-network pack (feedforward [3,2], skip [3,2], feedforward [2]; N(0,0.01) kernels, seed 20260101) with 1722-wide input, all numbers from plain NumPy (`predict` rows: per-network `raw`, `ic50`, per-layer outputs, ensemble, percentile).

Expected numbers quoted below are the oracle's; tolerances are stated per row. External tests (M26-M30) use `[Category("RequiresExternalData")]`, read the directory `models.combined` of `models_class1_pan.selected.20200610` from the environment variable `SEQERON_MHCFLURRY_PAN_DIR` (ASM-5) and use `Assume.That(...)` (existing repo mechanism, e.g. `LimitationPolicy_Strict_Tests`) so that they are reported Inconclusive with the reason "requires external data: set SEQERON_MHCFLURRY_PAN_DIR (hand-off package)" and never pass silently; `Assert.Ignore` is not used. They are part of the owner hand-off package.

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | `ReadNpz` of a real-layout npz | Each `weights_*.npz` of the tiny model dir (written by `numpy.savez`): arrays in index order | network 0: shapes `[0,777] [1722,3] [3] [3,2] [2] [2,1] [1]`; network 1 (skip): `[0,777] [1722,3] [3] [1725,2] [2] [2,1] [1]`; network 2: `[0,777] [1722,2] [2] [2,1] [1]`; sum of each kernel/bias equals oracle `kernel_sum`/`bias_sum` (within 1e-9 abs: float32 summed in double, identical operands) | S6 pt 2-4, S4 pt 2, O1 `network` rows |
| M2 | Empty `(0,777)` array accepted | `array_0` of every file | `Shape = [0,777]`, `Data.Length = 0`, no exception | S2 corner 5, S4 pt 2 |
| M3 | `ReadNpy` header details (hand-built bytes per S6) | v1.0 header (len 118 style, padded to 64, `{'descr': '<f4', 'fortran_order': False, 'shape': (2, 3), }`) with 6 float32 `[1,2,3,4,5,6]` | shape `[2,3]`, data `1..6` C order exactly (row 1 = 1,2,3); v2.0 header (4-byte length) of the same array gives the same result; 1-D shape `(3,)` and scalar-free shapes | S6 pt 2-6 |
| M4 | `ReadNpy`/`ReadNpz` rejects | bad magic; `descr` `'|O'` (object, pickle); `'>f4'`; `'<f8'`; `fortran_order True`; data shorter than shape*4; header length past EOF; npz members `array_0, array_2` (gap) or no `array_` members | each `InvalidDataException` (never a pickle load, never a partial array) | S6 pt 5, Evidence corner 1-3 (ASM-2 for fortran) |
| M5 | `ReadManifest` quoted CSV | tiny `manifest.csv` (config_json contains commas, quotes, newlines-free JSON) | 3 entries, names `PAN-CLASS1-1-00000000a11ce000/1/2` in this order, allele `pan-class1`, `ConfigJson` parses as JSON with `hyperparameters.layer_sizes` `[3,2] [3,2] [2]`; header other than `model_name,allele,config_json` -> `InvalidDataException`; no data rows -> `InvalidDataException` | S2 pt 4, S4 pt 3 |
| M6 | `ParseArchitecture` accepts | oracle `config_case` rows `ff_ok` -> `(false,[3,2])`; `skip_ok` -> `(true,[3,2])`; `dropout_zero_ok` -> `(false,[3,2])` | exact tuples; hidden sizes in order | S2 pt 5 (dropout only if >0), S4 pt 3, A2-A8 |
| M7 | `ParseArchitecture` rejects unsupported | the 19 oracle `config_case` rows with `expect=reject` other than the two malformed rows: `batch_norm, relu, output_linear, locally_connected, peptide_dense, allele_dense, merge_multiply, merge_activation, pad_middle, max_length_12, one_hot_peptide, one_hot_allele, two_outputs, unknown_topology, no_layers, batch_norm_layer_only, conv1d_layer, units_mismatch, hidden_activation_in_json` | `NotSupportedException`, message names the offending key/layer (`batch_normalization`, `activation`, `Conv1D`, `units`, ...) | A2, A4, A6, A8, A9, A10; S2 pt 5; O1 `config_case.why` |
| M8 | `ParseArchitecture` malformed | oracle rows `malformed_network_json` (`{not json`), `missing_topology` (hyperparameters key absent); also `null`/empty string | rows -> `InvalidDataException`; null -> `ArgumentNullException` | O1 `config_case` |
| M9 | Layer mapping + shape rules (converter, positive) | `ReadModelDirectory` of the tiny dir | `Layers` per network: `(1722,3)(3,2)(2,1)`; skip `(1722,3)(1725,2)(2,1)`; `(1722,2)(2,1)`; `WithSkipConnections` = false,true,false; `array_0` not in layers; manifest order kept; biases lengths 3,2,1 | S4 pt 2-4, INV-2, O1 `layer_shapes` |
| M10 | Shape rules (negative; hand-built npz per S6, otherwise the tiny dir) | (a) skip network whose layer 1 has `in = 3` instead of 1725; (b) first layer `in = 1721`; (c) output kernel `(2,2)`; (d) bias length != out; (e) odd number of arrays after `array_0`; (f) weights file of a manifest row missing; (g) hyperparameter says `with-skip-connections` but shapes are feedforward; (h) manifest `allele != pan-class1` | each `InvalidDataException` (h: `NotSupportedException`), destination stream length 0 (INV-6) | S4 pt 4 (`1978 = 1722+256`, `768 = 256+512`), INV-2, Evidence corner 7 |
| M11 | Converter output equals independent pack | `ConvertModelDirectory(tinyDir, ms, appendChecksum:false)` | bytes identical to `mhcflurry_tiny_pack.bin` (69,112 B, sha256 `ee656c75831a9a34bac9ace0e1ec051abb78233a47295d2e8e043e3827d9776e`; first 12 bytes `4D 48 43 46 | 01 00 00 00 | 03 00 00 00`); `PackSummary.NetworkCount=3`, `Bytes=69112`, `BodySha256` equals the oracle value | format spec of `LoadWeightPack`, O1 meta (pack written by `struct.pack` in Python) |
| M12 | `WritePack` from records | `WritePack` of the records read by `ReadModelDirectory` (no checksum) and of hand-built records | same bytes as M11; with `appendChecksum=true` the output = body ‖ `4D484353` ‖ the 32 SHA-256 bytes, i.e. hex tail `4d484353ee656c75831a9a34bac9ace0e1ec051abb78233a47295d2e8e043e3827d9776e`, total 69,148 B | ASM-1, S7, O1 meta `checksum_trailer_hex` |
| M13 | Pack round trip + prediction vs oracle | `LoadWeightPack(tiny pack)` (also with trailer) and `Network.PredictIc50(peptide, pseudosequence)` for the 14 `predict` rows (7 peptides x HLA-A*02:01 / HLA-B*07:02) | each of the 3 network IC50s equals oracle `ic50` with relative 1e-9 (float32 kernels identical; double arithmetic vs numpy float64; observed 1e-15); e.g. SIINFEKL/A*02:01: 90.72432448610334, 26.50898459812111, 227.62468943646738 | S2 pt 5,7; O1 `predict`; Evidence U2-8 |
| M14 | Ensemble = geometric mean | `PredictIc50WithPseudosequence(networks, p, pseudo)` for the 14 rows; single-network ensemble | equals `ensemble_ic50` with relative 1e-9 (SIINFEKL/A*02:01 81.80478999830062; ACDEF/A*02:01 60.50864742202211; NLVPMVATV/B*07:02 76.89533291154609); a 1-network pack gives that network's IC50 exactly; a 2-network pack of the same network twice equals the single one (1e-12 rel) | S2 pt 8, INV-4 |
| M15 | Hand computation (zero-kernel network) | records built in code: hidden layer 1 unit, all-zero kernel `(1722,1)`, bias `b1 = 0.5`; output kernel `w2 = 2.0`, bias `b2 = -0.25` | `ForwardRaw = sigmoid(2*tanh(0.5) - 0.25)` = 0.662450643704405 (hand value; the test computes it from the closed form (`tanh(0.5)=0.46211715726000974`, `z=0.6742343145200195`, `sigmoid(z)=1/(1+e^-z)`), IC50 = `50000^(1-y)` = 38.55975805300838; within 1e-12 relative of the closed form | Evidence "tiny synthetic pack (hand computation)", S2 pt 5,7 |
| M16 | `ValidatePack` good / bad | (a) tiny pack plain; (b) with trailer; (c) body byte flipped (positions 0, 4, 12, 100, 69,111); (d) digest byte flipped; (e) truncated at 20 bytes / mid-layer; (f) bad magic; (g) version 2; (h) extra bytes that are not an exact trailer; (i) 0 networks | (a) `IsValid`, `NetworkCount=3`, `HasChecksum=false`; (b) valid, `HasChecksum=true`; (c)-(i) `IsValid=false`, non-empty `Error` (c, d mention checksum), no exception; `LoadWeightPack` of (c) -> `InvalidDataException` | ASM-1, S7, INV-7, LoadWeightPack contract |
| M17 | `PercentRankTable.Read` + transform (synthetic) | tiny `percent_ranks.csv` (alleles `HLA-A*02:01`, `HLA-B*07:02`; 11 edges `1.0 .. 50000.0`; cdf for A*02:01 `[0,0,0,0,1/3,3,11.667,30.333,66,86.667,98,100,100]`) and the oracle `percent_rank` probes | `Edges.Count=11`; for A*02:01 x = 0.5, 1.0, 1.0001, 2.9505093853369178, 8.705505632961238, 7.3 -> 0; 50.0 -> 0.3333333333333333; 332.1 -> 11.666666666666666; 1000.0 -> 30.333333333333336; 11927.2 and 16946.22638669916 -> 86.66666666666667; 49999.0 and 50000.0 -> 98.0; 60000.0 -> 100; NaN -> NaN (all within 1e-12 abs, table lookup); B*07:02 probes likewise (11927.2 -> 70.33333333333334; 49999 -> 92.00000000000001) | S2 pt 10, S4 pt 5, O1 `percent_rank` (also cross-checked against mhcflurry `HistogramPercentRankTransform`, exact) |
| M18 | Percent-rank boundaries and clipping | `Transform(edges, cdf, x)` static: oracle `percent_clip` row (edges [1,10,100], cdf [0,0,50,100.00000000000001,100], x = 150) and boundary sweep | clip row -> exactly 100.0 (never > 100); x < edges[0] and x = edges[0] -> 0; x = edges[^1] -> `cdf[len-2]` (98.0 in the synthetic table), NOT 100; x > edges[^1] -> 100; stored 100.00000000000001 never returned | S2 pt 10, S4 pt 5, U2-1 (corrects Evidence M10) |
| M19 | Equal-pseudosequence fallback | table + allele sequences of the tiny dir: `HLA-A*02:09` has no column but the sequence of `HLA-A*02:01`; `HLA-A*01:01` has no column and no equal-sequence donor | `Transform("HLA-A*02:09", 332.1) = 11.666666666666666` (= donor); `TryTransform("HLA-A*01:01", ...)` false and `Transform` -> `KeyNotFoundException`; `MhcflurryModelSet.Predict` for that allele throws `KeyNotFoundException` (decision, Section 7 item 4) and `TryPredict` returns false | S2 pt 11, O1 `percent_fallback`, U2-3 |
| M20 | `ReadAlleleSequences` | tiny `allele_sequences.csv` (4 rows) and hand-built invalid inputs | 4 entries, `HLA-A*02:01 -> YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA`, `HLA-B*07:02 -> YYSEYRNIYAQTDESNLYGLSYDDYYTWAERAYEWYA`; a 36- or 39-residue sequence, duplicate allele, header != `allele,sequence`, residue outside `ACDEFGHIKLMNPQRSTVWYX` -> `InvalidDataException` | S4 pt 1 (37 residues), S5 pt 1 (39 residues -> not this release) |
| M21 | `NormalizeAlleleName` (oracle names, no alias) | the `normalized_no_alias` column of the 30 rows | `HLA-A*02:01` <- `HLA-A*02:01`, `HLA-A0201`, `HLA-A*0201`, `A*02:01`, `A0201`, `a*02:01`, `HLA-A*02:01:01`, `HLA-A*02:01:01:01`, `"  HLA-A*02:01 "`, `"HLA-A*02:01 "`; `HLA-B*07:02` <- `B0702`; `HLA-C*07:02` <- `HLA-Cw0702`, `Cw*0702`; `HLA-C*01:01`, `HLA-B*44:01` unchanged (aliases `C*01:02`, `B*44:02` are NOT applied, ASM-4); `HLA-A*02` -> `HLA-A*02`; E/G/B*57:01/A*24:02/A*68:01/A*99:99 unchanged (syntax only); null for `HLA-A2`, `HLA-A*02:01N`, `HLA-DRB1*01:01`, `foo`, `""`; non-HLA `H-2-Kb` -> null (ASM-3); INV-8 on every non-null output | O1 names (mhcflurry 2.5.45 `normalize_allele_name`), U2-4 |
| M22 | `TryNormalizePeptide` | oracle `peptide_valid` rows + real `affinity_invalid` rows | `ACDE` false; `ACDEF` true; `ACDEFGHIKLMNPQR` true; `ACDEFGHIKLMNPQRS` false; `SIINFEKLX` false; `SIINFEKL*` false; `""` false; `siinfekl` true with `normalized = "SIINFEKL"`; `SIIN` false | S2 pt 9, U2-2, O1 `peptide_valid`/`affinity_invalid` |
| M23 | Model-set end-to-end on the tiny dir | `MhcflurryModelSet.Load(tinyDir)`; `Predict(p, allele)` for the 14 `predict` rows with allele spelled as `HLA-A0201`/`B0702`-style variants | `Ic50Nm` = `ensemble_ic50` (1e-9 rel), `Percentile` = oracle `percentile` (SIINFEKL/A*02:01 3.0; NLVPMVATV/A*02:01 0.3333333333333333; ACDEFGHIKLMNPQR/A*02:01 11.666666666666666; within 1e-12); `TryPredict("SIIN", ...)` false; `Predict("SIINFEKLX", ...)` throws `ArgumentException`; unknown allele `KeyNotFoundException`; null args `ArgumentNullException`; lowercase peptide equals uppercase | S2 pt 7-11, O1 `predict` |
| M24 | `FromIc50` + presentation combiner | `ReadPresentationWeights` of the 2020 `weights.csv` text (rows `without_flanks: -6.185912508465581, 10.509826677443527, 3.538129433173566`; `with_flanks: -6.36100196056382, 10.535335602782537, 3.8024391032192715`; columns `intercept,affinity_score,processing_score`); oracle `presentation` rows (no model files needed) | `PresentationScore(11927.164294664875, 0.26470959186553955, w)` = 0.020690199901107573; SLLMWITQC (332.1229963004932, 0.007343657314777374) 0.21597140727156725; NLVPMVATV (16.570968565956168, 0.5330078601837158) 0.9701869575715699; GILGFVFTL (19.955121600426548, 0.2135334610939026) 0.8976783957944487; KLVALGINAV (33.40651415435265, 0.15578731894493103) 0.8125816781237513 (numpy values; within 1e-12 abs; reference tool values agree to 2e-16); `FromIc50(1)=1`, `FromIc50(50000)=0`, `FromIc50(1e-300)=1` (clip), `FromIc50(1e9)=0`, `FromIc50(11927.16)=0.13247` (hand check Evidence, 5 digits); with_flanks row selects the other coefficients | S2 pt 7,12; S4 pt 6; U2-7 |
| M25 | Delegate smoke | `MhcflurryWeightPack.LoadWeightPack` on the checksummed tiny pack equals `MhcflurryAffinityPredictor.LoadWeightPack` on the plain pack (3 networks, identical predictions); corrupted checksum -> `InvalidDataException` | LoadWeightPack contract; ASM-1 |
| M26 | **[External]** real 2020 pan: end-to-end ensemble | `MhcflurryModelSet.Load($SEQERON_MHCFLURRY_PAN_DIR)`; 105 oracle `affinity` rows (7 alleles x 15 peptides): `Predict` | `Ic50Nm` within relative 1e-5 of oracle `ic50` (torch float32 vs C# double; observed numpy-vs-reference <= 2e-7, per-model <= 3.2e-6); named values for HLA-A*02:01: SIINFEKL 11927.16048, SLLMWITQC 332.123124, NLVPMVATV 16.570968, GILGFVFTL 19.955123, KLVALGINAV 33.406513; `Percentile` equals oracle `percentile` within 1e-9 (smallest relative distance of any value to a bin edge is 3.0e-5, above the tolerance); A*02:01 SIINFEKL percentile 6.296, NLVPMVATV 0.06075; HLA-A*24:02 SIINFEKL 9.652375 (fallback donor A*24:01) | S2 pt 5-11, Evidence "Oracle probe results", U2-3, U2-5 |
| M27 | **[External]** per-model agreement and order | the 10 `Network.PredictIc50` for SIINFEKL / HLA-A*02:01 | in manifest order 11518.736361, 11800.173399, 13246.904605, 6859.731723, 13493.186448, 19375.910671, 6951.94963, 16710.110501, 11483.193759, 13524.791642, each within relative 1e-5 | Evidence "Oracle probe results", S4 pt 3 |
| M28 | **[External]** converter on the real directory | `ConvertModelDirectory(realDir, hashingSink, appendChecksum:false)` (streamed, no 80 MB buffer) | `NetworkCount=10`; `Bytes = 80,029,068`; `BodySha256 = 23268304339134557388f0e787c9431194c770e07830379ccc1c0276131056d3` (oracle `meta.pack_sha256`); topologies/hidden sizes per `real_model` rows (6 feedforward, 4 skip: `[1024,512]`, `[256,512,512]`, `[1024,1024]`, `[256,512]`, `[1024,512]`, `[1024,1024]`, `[256,256,512]`, `[256,512,512]`, `[512,512]`, `[1024,512]` in manifest order); skip `[256,512,512]` kernel shapes `(1722,256)(1978,512)(768,512)(512,1)`; `array_0` shape `(0,777)` accepted | S4 pt 1-4, U2-6, O1 meta |
| M29 | **[External]** real percent-rank table | `PercentRankTable.Read(percent_ranks.csv)` (83 MB file; streamed) | 6,417 alleles; 1000 edges, first 1.0, last 50000.0; A*02:01: `Transform(11927.16048)=6.296000000000002`, 332.123124 -> 1.1306249999999993, 16.570968 -> 0.06075000000000004, 19.955123 -> 0.09700000000000007, 33.406513 -> 0.2229999999999999, 49461.39154905531 -> 100, 50000.0 -> 100, 0.5 and 2.5 -> 0, NaN -> NaN; B*07:02: 50000.0 -> 99.99999999999996 (within 1e-9 of 100, not above 100), 11927.16048 -> 4.280875000000001 | S2 pt 10, S4 pt 5, U2-1, O1 `percent_rank` |
| M30 | **[External]** real allele table + names | `ReadAlleleSequences(allele_sequences.csv)` and `NormalizeAlleleName` resolution against it | 14,993 rows, 11,609 `HLA-`, all length 37; `HLA-A*02:01 -> YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA`; `HLA-A*24:02` shares the sequence of `HLA-A*24:01` | S4 pt 1, O1 `allele_table` |

(Tests without Evidence in the "Evidence" column: none. M19's last clause is a decision recorded in Section 7 item 4.)

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | 2.3.0 release detection | model directory with a 39-residue `allele_sequences.csv` row (`HLA-A*01:01,YFGERAMPYQENMAHTDANTLYGIIYRDYTWVARVYRGY`), or `percent_ranks.json` and no `percent_ranks.csv`, or first kernel `(1024,1764)` | `NotSupportedException` whose message contains "pack v2" / "2.3.0" (never mis-read) | S5 pt 1-3, A15, A16 |
| S2 | `info.txt` provenance | `ReadInfo(TextReader)` of the tiny dir `info.txt` (and the 2020 text `trained on Wed Jun 10 06:40:35 2020 / package mhcflurry 1.7.0`) | keys `trained on`, `package` returned; carried into `PackSummary.Provenance` | S4 pt 1, S4 `info.txt` |
| S3 | Archive checksum helper | `VerifyArchiveSha256(path, expected)` on a small temp file with known sha256 (`abc` -> `ba7816bf...15ad`) and on mismatch | true / false; case-insensitive hex; catalogue values recorded in Evidence S3 pt 3 | S3 pt 3, S7 |
| S4 | Determinism (INV-5) | convert the tiny dir twice, and with different manifest whitespace | byte-identical output | INV-5 |
| S5 | Network count / order preserved with duplicates | manifest with two identical architectures and different weights | 2 networks in manifest order | Evidence corner 8 |
| S6 | Additional manifest rejects | duplicate `model_name`; blank config_json; extra columns tolerated; header only | `InvalidDataException` (extra columns accepted) | CSV robustness |
| S7 | Percent-rank monotonic sweep (INV-3) | 2,000 log-spaced x in [0.5, 60000] on the synthetic table | non-decreasing, within [0,100] | INV-3 |
| S8 | Presentation monotonicity (INV-10) | grid of (ic50, processing) with the two 2020 weight rows | score strictly decreasing in ic50, strictly increasing in processing, in (0,1) | INV-10 |
| S9 | Null / argument contracts | null streams, readers, paths, empty network list for `WritePack` | `ArgumentNullException` / `ArgumentException` | API contract |
| S10 | Directory I/O errors | missing directory, missing `manifest.csv`, unreadable npz | `DirectoryNotFoundException` / `FileNotFoundException` / `InvalidDataException`, destination untouched | INV-6 |
| S11 | `.npz` with deflate members | npz written with `numpy.savez_compressed` semantic (deflate) | read identically | S6 pt 1 (zip) |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | `percent_ranks.json` (`compact-log-survival-linear-v1`) reader | 2.3.0 release | out of scope this unit (Section 7 item 1) | S5 pt 3, Evidence C1 |
| C2 | Conv1D processing network forward pass | pack v2 | out of scope; presentation percentile `100 - transform(score)` also deferred | S4 pt 7, Evidence C2 |
| C3 | 2.3.0 pan end-to-end (SIINFEKL 6249.061899, SLLMWITQC 375.315142, NLVPMVATV 34.716634, GILGFVFTL 25.841357, KLVALGINAV 32.828347) | pack v2 + 39-aa table | out of scope; numbers retained for the follow-up unit | S5, Evidence C3 |
| C4 | MCP workspace-handle variant | U7 of the process | when MCP-WORKSPACE-001 is on the branch | Evidence C4 |
| C5 | Fuzz of the `.npy` header / manifest CSV | random byte flips of the tiny npz | only `InvalidDataException`/`NotSupportedException`, never another exception type, no hang | heavy tier (written once at batch end) |
| C6 | Property: random valid synthetic pack round-trips | seeded random layer sizes | INV-1, INV-2 hold | heavy tier |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/MhcflurryAffinityPredictor_PredictIc50_Tests.cs` tests the B26 predictor with the two committed nets `mhcflurry_single_net.bin` / `mhcflurry_skip_net.bin` (real 2020 weights of the smallest members; existing resources, untouched). No test exists for any item of this unit (the new class does not exist yet).

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1-M30, S1-S11 | ❌ Missing | new unit, no code yet |
| C1-C4 | ❌ Missing | declared out of scope (documented) |
| C5-C6 | ❌ Missing | heavy tier at batch end |

### 5.3 Consolidation Plan

- **Canonical files** (`tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/`): `MhcflurryWeightPack_ReadNpz_Tests.cs` (M1-M4, S11), `MhcflurryWeightPack_ReadManifest_Tests.cs` (M5, S6), `MhcflurryWeightPack_ParseArchitecture_Tests.cs` (M6-M8), `MhcflurryWeightPack_ConvertModelDirectory_Tests.cs` (M9-M12, S1, S2, S4, S5, S9, S10), `MhcflurryWeightPack_ValidatePack_Tests.cs` (M13-M16, M25), `PercentRankTable_Transform_Tests.cs` (M17-M19, S7), `MhcflurryWeightPack_Names_Tests.cs` (M20-M22), `MhcflurryModelSet_Predict_Tests.cs` (M23, M24, S8), `MhcflurryWeightPack_RealWeights_Tests.cs` (M26-M30, `[Category("RequiresExternalData")]`). Helper (test-only) `Helpers/MhcflurryTestPack.cs` extracts the embedded zip and builds hand-made npz bytes per S6.
- **Remove:** none.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| the nine files above | Canonical | filled in U4/U5 |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | M1-M30 | ❌ Missing | pending (U4) | ☐ |
| 2 | S1-S11 | ❌ Missing | pending (U4) | ☐ |

**Total items:** 2 groups (30 MUST + 11 SHOULD)
**✅ Done:** 0 | **⛔ Blocked:** 0 | **Remaining:** 41

### 5.6 Post-Implementation Coverage

(Filled after U5.)

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| — | — | pending |

---

## 6. Assumption Register

**Total assumptions:** 5 (design decisions of the unit with no external source; each is verifiable against a stated oracle value or is test-environment configuration)

| # | Assumption | Used In |
|---|-----------|---------|
| ASM-1 | The checksum is a 36-byte trailer `"MHCS" ‖ SHA-256(body)` appended after the `MHCF` v1 body. This is the unit's own design (no reference tool has a checksummed pack); it is backward compatible because `MhcflurryAffinityPredictor.LoadWeightPack` stops reading after the last network and ignores trailing bytes (read from its source; verify in M25). The digest values come from Python `hashlib` (O1), the algorithm from FIPS 180-4 (S7). | M12, M16, M25, INV-7 |
| ASM-2 | `fortran_order=True` and big-endian arrays are rejected instead of being transposed/converted (released files are C order little-endian; S6 pt 4 only says a reader must honour the flag). | M4 |
| ASM-3 | Allele-name normalisation is HLA class I only (A, B, C, E, F, G); non-HLA names (mouse `H-2-Kb`, class II, `HLA-DRB1`) return null although mhcflurry normalises some of them. | M21 |
| ASM-4 | The IMGT alias table of mhcgnomes (e.g. `HLA-C*01:01 -> C*01:02`, `HLA-B*44:01 -> B*44:02`, observed in O1) is NOT applied; the oracle column `normalized_no_alias` is the expectation. Rationale: the weights' own `allele_sequences.csv` keys are what the pseudosequence lookup needs. | M21 |
| ASM-5 | External-data tests locate the 2020 pan `models.combined` directory through the environment variable `SEQERON_MHCFLURRY_PAN_DIR` (name chosen like the repo's `SEQERON_BENCH_DIR`); unset or missing -> `Assume` failure (Inconclusive), documented in the hand-off package. | M26-M30 |

---

## 7. Open Questions / Decisions

1. **Release scope (decision).** In scope: the 2020 pan release (`models_class1_pan.selected.20200610`, Keras orientation `(in,out)`, 37-residue pseudosequence, CSV percent ranks), the exact layout handled by the existing `MHCF` v1 pack. The 2.3.0 release (torch orientation `(out,in)`, 39-residue pseudosequence 1764 inputs, `percent_ranks.json` `compact-log-survival-linear-v1`) needs a pack v2 and is OUT of scope for the converter; it is detected and refused (S1) and its oracle numbers are kept (C3). Pack v2 is a candidate follow-up unit; the lead decides.
2. **Class II is BLOCKED** (Evidence "Unreachable sources"): MHCflurry has no class II predictor; MHCnuggets weights/format/redistribution were not opened. No class II code or test in this unit.
3. **Presentation/processing.** Only the logistic combiner (M24, pure function, no weights file needed) is in scope. The processing network (Conv1D, 8 models with and without flanks) and the presentation percentile (`100 - transform`, `percent_ranks.csv` with `bin,presentation_score`) need pack v2 (C2).
4. **Predict API on unknown alleles / percentile without donor.** The reference has two modes (`throw=True` ValueError, `throw=False` NaN). `Predict` follows `throw=True`, `TryPredict` follows `throw=False`; an allele with a pseudosequence but without any transform (no donor) throws `KeyNotFoundException` from `Predict` rather than returning IC50 with a NaN percentile. The lead may prefer a NaN percentile; M19/M23 would then change.
5. **Licence of the trained weights** (Evidence S3 pt 5) is not stated by an opened source: the weights stay out of the repo; the committed synthetic pack contains only random numbers from a seeded generator; the small real-oracle rows contain only predicted numbers, not weights.
6. **Evidence corrections applied here:** Evidence M10 (x = 50000 does not always give 100) and M13 (lowercase accepted) are superseded by M18 and M22 per the U2 addendum.
7. **csproj.** U4 must add `EmbeddedResource` entries for the five new `TestData/Mhcflurry` files (`mhcflurry_tiny_pack.bin`, `mhcflurry_tiny_model_dir.zip`, three `*.jsonl.gz`), the layout test `TestData_CorpusLayout_Tests` must stay green (no plain `.jsonl` next to a `.gz`: none).
8. **Hand-off package (external data, owner's machine).** Download `models_class1_pan.selected.20200610.tar.bz2` (164,078,746 B, sha256 `8ad0f8ca09945889a1772f482f01d0500b6a8e38142a1882d0280c6fbc1aac61`) from the GitHub release `pre-2.0`, extract, `export SEQERON_MHCFLURRY_PAN_DIR=<...>/models.combined`, run `dotnet test --filter "Category=RequiresExternalData&FullyQualifiedName~Mhcflurry"`; M26-M30 must then pass (Inconclusive without the variable). The oracle values are regenerated by `python -I tools/review/oracles/B29/mhc_weights_oracle.py real --archive <tar.bz2> --work <empty dir> --out tests/Seqeron/Seqeron.Genomics.Tests/TestData/Mhcflurry` (needs `pip install mhcflurry==2.5.45 torch` from the CPU wheel index).
