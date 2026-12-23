# Evidence Artifact: MHC-WEIGHTS-001

**Test Unit ID:** MHC-WEIGHTS-001
**Algorithm:** MHCflurry model-pack converter / reader / validator (MHCflurry 2.x on-disk layout -> repo `MHCF` weight pack; percent-rank tables; presentation combiner)
**Date Collected:** 2026-12-23
**Status:** research-grade, alpha, not for clinical or diagnostic use. Phase U1 (sources only, no C# code).
**Client name used for every fetch:** `Seqeron-review/1.0`.

---

## Summary for the lead (read first)

* **The real model files ARE obtainable from this sandbox.** `curl -L` on the GitHub release URLs from `downloads.yml` works (302 -> `release-assets.githubusercontent.com`, 200). Earlier 403s were from `api.github.com` (still 403) and from `curl -I` without `-L`. Downloaded and extracted here: `models_class1_pan.selected.20200610` (164,078,746 B), `models_class1_presentation.20200611` (135,359,558 B), `models_class1_processing.selected.20200611` (707,869,322 B), and the 2.3.0 weight release `models_class1_pan.selected.20260928` (180,934,105 B), `models_class1_presentation.20260928` (160,356,140 B).
* **A real oracle CAN be run here.** `pip install mhcflurry==2.5.45` + CPU `torch` (from `download.pytorch.org/whl/cpu`) works in a fresh venv under Python 3.13 (about 3 minutes, no TensorFlow needed). mhcflurry 2.5.45 loads the 2020 Keras-format `.npz` weights and the 2026 PyTorch-format weights, and produced the numbers in "Oracle probe results".
* **Weights format:** both releases ship `weights_<model_name>.npz` (uncompressed NumPy zip, members `array_0.npy` .. `array_N.npy`, little-endian float32) + `manifest.csv` (columns `model_name,allele,config_json`) + `allele_sequences.csv` + `percent_ranks.csv` (2020) or `percent_ranks.json` (2026). **No `.h5`/Keras HDF5 file ships.** The Keras architecture is embedded as `network_json` inside `config_json`. No TensorFlow is needed to read it.
* **The existing C# `LoadWeightPack` layout matches the 2020 `models_class1_pan` models exactly** (verified by an independent numpy re-implementation, agreement to about 5e-7 relative, see below). It does **not** fit the 2.3.0 (2026) release (39-residue pseudosequence, torch kernel orientation `(out,in)`, different percent-rank file), the processing predictor (Conv1D), or the presentation combiner (logistic regression). See "Stage A findings / mismatches".

---

## Online Sources

### S1. MHCflurry 2.0 paper (O'Donnell, Rubinsteyn, Laserson 2020, Cell Systems 11(1):42-48.e7)

**URL:** https://doi.org/10.1016/j.cels.2020.06.010
**Accessed:** 2026-12-23
**Authority rank:** 1 (primary paper)
**Retrieved by:** Abstract only, through the Semantic Scholar Graph API `https://api.semanticscholar.org/graph/v1/paper/DOI:10.1016/j.cels.2020.06.010?fields=title,abstract,openAccessPdf` (curl, HTTP 200). The full text could NOT be opened (see "Unreachable sources"). Nothing below is attributed to the paper beyond its abstract.

**Key Extracted Points (abstract, verbatim):**

1. "Here, we developed an integrated predictor of MHC class I presentation that combines new models for MHC class I binding and antigen processing."
2. "Considering only peptides first predicted by the binding model to bind strongly to MHC, the antigen processing model is trained to discriminate published mass spectrometry-identified MHC class I ligands from unobserved peptides."
3. "Our predictors are implemented in the open source MHCflurry package, version 2.0" (sentence continues beyond the 1,900 characters returned).
4. Semantic Scholar reports the article as open access, licence `CCBY`.
5. Citation: O'Donnell T, Rubinsteyn A, Laserson U. *Cell Syst.* 2020;11(1):42-48.e7. doi:10.1016/j.cels.2020.06.010 (also printed in the package README, S3).

The architecture/ensemble/percentile details are therefore taken from the reference implementation and the released model files (S3-S6), not from the paper text.

---

### S2. PyPI metadata and sdists of `mhcflurry`

**URL:** https://pypi.org/pypi/mhcflurry/json ; sdists under https://files.pythonhosted.org/packages/... (URLs in the JSON)
**Accessed:** 2026-12-23
**Authority rank:** 3 (reference implementation, official distribution)
**Retrieved by:** `curl -A Seqeron-review/1.0`; sha256 as listed by PyPI: 2.0.0 `a1d2fde8...d28f`, 2.0.6 `06f68b39...c741`, 2.1.5 `7536096d...29ae`, 2.2.0 `aaf352d3...9b5c`, 2.5.45 `e747ece7...bbe6e`. Unpacked into a scratch directory; source read: `class1_affinity_predictor.py`, `class1_neural_network.py`, `class1_presentation_predictor.py`, `class1_processing_neural_network.py`, `common.py`, `amino_acid.py`, `encodable_sequences.py`, `regression_target.py`, `ensemble_centrality.py`, `percent_rank_transform.py`, `downloads.yml`, `README.md`, `LICENSE` (2.0.6) and `keras_model_config.py`, `compact_percent_rank_transform.py`, `pytorch_layers.py`, `downloads.yml` (2.5.45).

**Key Extracted Points:**

1. **Releases:** latest on PyPI at access time is `2.5.45` (2026-12-18). `requires_python >=3.11`; `requires_dist` includes `torch>=2.0.0`, `numpy>=2,<3`, `pandas>=3,<4` (no TensorFlow). 2.0.x-2.1.x used TensorFlow/Keras (README 2.0.6: "you will also need to install tensorflow version 2.2.0 or later"). Licence: `License-Expression: Apache-2.0` (PKG-INFO 2.5.45); README: "MHCflurry is released under the Apache License 2.0." The repository `LICENSE` file is the Apache License Version 2.0.
2. **On-disk predictor layout** (`Class1AffinityPredictor.save/load`, 2.0.6): `manifest.csv`; per-model `weights_<model_name>.npz` (`weights_path`: `join(models_dir, "weights_%s.npz" % model_name)`); optional `allele_sequences.csv` (read with `index_col=0`, first column = sequence); optional `percent_ranks.csv` (`index_col=0`; one column per allele); `info.txt` (tab-separated "trained on"/"package"/"hostname"/"user").
3. **npz writer/reader** (`common.py`): "Save model weights to the given filename using numpy's ".npz" format." `numpy.savez(filename, **dict((("array_%d" % i), w) for (i, w) in enumerate(weights_list)))`; load: `weights = [loaded["array_%d" % i] for i in range(len(loaded.keys()))]`. Order of arrays = Keras `model.get_weights()` order (layer creation order, kernel then bias per layer).
4. **manifest.csv:** columns `model_name,allele,config_json` (pan: `allele == "pan-class1"`). `config_json` is a JSON object with keys `hyperparameters`, `network_json` (the Keras `model.to_json()` string, keras_version 2.3.1, backend tensorflow for the 2020 release), `fit_info`, etc. 2026 manifest additionally carries `checkpoint_*` keys (removed columns recorded in `inference_export.json`).
5. **Architecture builder** (`make_network`, 2.0.6, verbatim structure): peptide input `Input(shape=(45,21))`; `Flatten`; optional `peptide_dense_layer_sizes` Dense; optional `BatchNormalization` ("batch_norm_early"); allele input = `Embedding(name="allele_representation", ..., trainable=False)` -> optional allele Dense -> `Flatten("allele_flat")`; `concatenate([peptide, allele])` (merge method `concatenate`, order peptide first then allele); for each `layer_size`: (topology `with-skip-connections`: `densenet_layers.append(current_layer)`; if `len(densenet_layers) > 1`: `current_layer = keras.layers.concatenate(densenet_layers[-2:])` else the first) then `Dense(layer_size, activation=activation)`, optional `BatchNormalization("batch_norm_%d")`, `if dropout_probability > 0: Dropout(rate=1 - dropout_probability)`; finally `Dense(num_outputs, kernel_initializer=init, activation=output_activation, name="output")`. Source comment: "Note that when using densenet topology, we intentionally do not have any skip connections to the final output node."
6. **Peptide encoding** (`encodable_sequences.py`, `left_pad_centered_right_pad`): docstring "Encoding that makes no assumptions on anchor positions but is 3x larger than pad_middle, since it duplicates the peptide (left aligned + centered + right aligned). This is what is used for the pan-allele models." Example `AAAACDDDD -> AAAACDDDDXXXXXXXXXAAAACDDDDXXXXXXXXXAAAACDDDD`. Code: `result[:, :length] = seq`; `result[:, -length:] = seq`; `center_left_padding = int(math.floor((max_length - length) / 2))`; `center_left_offset = max_length + center_left_padding`; `result[center_left_offset : center_left_offset + length] = seq`; "We arbitrarily set a minimum length of 5". Result shape `3 * max_length` index positions, then `BLOSUM62` vector-encoded (`amino_acid.py`: `AMINO_ACIDS` = sorted 20 one-letter codes + `X`, 21 wide; raw BLOSUM62 integers, no scaling).
7. **Output transform** (`regression_target.py`): `to_ic50(x, max_ic50=50000.0) = max_ic50 ** (1.0 - x)`; `from_ic50(ic50) = clip(1 - log(max(ic50,1e-12)) / log(50000), 0, 1)`.
8. **Ensemble combination** (`predict_to_dataframe`, `ensemble_centrality.py`): `DEFAULT_CENTRALITY_MEASURE = "mean"`; `logs = numpy.log(predictions_array); log_centers = centrality_function(logs); df["prediction"] = numpy.exp(log_centers)` (`"mean"` = `numpy.nanmean(axis=1)` of log values; also `median`, `robust_mean`). `prediction_low/high` = `exp(nanpercentile(logs, 5/95))`.
9. **Input validation in the predictor** (2.0.6 `predict_to_dataframe`): supported lengths = intersection of network ranges (here `(5, 15)`); peptides must match `^[ACDEFGHIKLMNPQRSTVWY]+$` else (with `throw=False`) the prediction is `NaN` (observed: `SIINFEKLX` -> NaN); unsupported allele -> `ValueError` "No sequences for allele(s)" or NaN. The encoder itself (`allow_unsupported_amino_acids`) would map unknown residues to `X`, but the predictor rejects them first.
10. **Percent-rank transform** (`percent_rank_transform.py`): `fit`: `(hist, bin_edges) = numpy.histogram(values, bins=bins)`; `cdf = ones(len(hist)+3)*nan; cdf[0]=0; cdf[1]=0; cdf[-1]=100; cumsum(hist*100/sum(hist)) -> cdf[2:-1]`. `transform(values)`: `indices = numpy.searchsorted(self.bin_edges, values); result = self.cdf[indices]; return numpy.minimum(result, 100.0)` (NaN in -> NaN out). `to_series`: `Series(cdf, index=[nan] + list(bin_edges) + [nan])`; `from_series`: `cdf = series.values; bin_edges = series.index.values[1:-1]`. Default bins for affinity: `to_ic50(numpy.linspace(1, 0, 1000))` (1000 edges, ic50 1.0 .. 50000.0). Calibration peptides: random peptides, `num_peptides_per_length` per supported length.
11. **Percentile fallback for alleles without a transform** (`percentile_ranks`): if the normalised allele has no transform, uses any other allele with an identical pseudosequence; else `ValueError` (or NaN with `throw=False`).
12. **Presentation predictor** (`class1_presentation_predictor.py`, 2.0.6): `weights.csv` (`index_col=0`; rows `without_flanks`, `with_flanks`; columns `intercept, affinity_score, processing_score`); `get_model`: sklearn `LogisticRegression` with `intercept_ = row.intercept`, `coef_ = row[model_inputs]`, `classes_ = [0,1]`; `df["affinity_score"] = from_ic50(df.affinity)`; `presentation_score = model.predict_proba(inputs)[:,1]`, i.e. `sigmoid(intercept + w_a*from_ic50(affinity) + w_p*processing_score)`; model name `with_flanks` if `n_flanks is not None` else `without_flanks`. Presentation percentile: `100 - percent_rank_transform.transform(presentation_scores)` with a single-column `percent_ranks.csv` (`bin,presentation_score`; default bins `numpy.linspace(0, 1, 1000)`).
13. **Processing predictor** is a different network (Keras `Conv1D`), see S5 point 6; it is not a dense MLP.
14. **Class II:** none of the `downloads.yml` bundles is class II (names: `models_class1_*`, `allele_sequences`, `data_*`). The 2.5.45 README only mentions "exploratory Class I -> Class II transfer" in a whitepaper title. MHCflurry provides **no class II predictor** (see S8 for the alternative).

---

### S3. MHCflurry `downloads.yml` (model catalogue) and documentation

**URL:** https://raw.githubusercontent.com/openvax/mhcflurry/master/mhcflurry/downloads.yml (HTTP 200, 44,032 B; default branch is `master`; `main` -> 404) and the 2.5.45 / 2.0.6 sdist copies; https://openvax.github.io/mhcflurry/model_downloads.html (HTTP 200)
**Accessed:** 2026-12-23
**Authority rank:** 3 (reference implementation metadata) / 2 (official documentation)

**Key Extracted Points:**

1. `current-release: 2.3.0` (2.5.45) / `current-release: 2.0.0` (2.0.6); `current-compatibility-version: 2`.
2. 2.0.0 release URLs (2.0.6 `downloads.yml`): `models_class1_pan` = `https://github.com/openvax/mhcflurry/releases/download/pre-2.0/models_class1_pan.selected.20200610.tar.bz2` (`default: false`); `models_class1_presentation` = `.../pre-2.0/models_class1_presentation.20200611.tar.bz2` (`default: true`); `models_class1_processing` = `.../pre-2.0/models_class1_processing.selected.20200611.tar.bz2`; `models_class1_pan_unselected` = `.../pre-2.0/models_class1_pan.20200610.tar.bz2`; `allele_sequences` (2.5.45) = `.../pre-2.1/allele_sequences.20231025.tar.bz2`.
3. 2.3.0 release (2.5.45 `downloads.yml`, with catalogue checksums): `models_class1_pan` = `.../2.3.0/models_class1_pan.selected.20260928.tar.bz2`, sha256 `cad3f90a84ef532b72758c00e98513421de3a74d2e0c81bfe1c3de46565d05ef`, size 180934105; `models_class1_presentation` = `.../2.3.0/models_class1_presentation.20260928.tar.bz2`, sha256 `768e360832b3d45dfe9d5e8cde4ffcb90abdb87773ca65f3a86ba7cc20f614db`, size 160356140 (default true); `models_class1_processing` = `.../2.3.0/models_class1_processing.selected.20260928.tar.bz2`, sha256 `a5d8fcd8836a97628db51b4b31098a27e0f16b4b8536a3e3312ea14a6afa75a4`, size 177897116. **Both 2.3.0 checksums were re-computed locally and match** (see "Datasets"). The 2020 archives carry no catalogue checksum; local sha256 recorded below.
4. Docs page: "Code and weights have separate versions. ... the current package uses the 2.3.0 weight release." "`models_class1_presentation` contains everything needed for affinity, processing, and presentation prediction, so users do not need to fetch the standalone `models_class1_pan`" (documentation text; `models_class1_pan` = "same weights as `models_class1_presentation`'s `affinity_predictor`").
5. **Licence of the weights:** no separate model licence statement was found in the repository files read (README: package "released under the Apache License 2.0"; archives contain no LICENSE file). The existing repo notice `Resources/MHCFLURRY_NOTICE.txt` already treats the bundled table as Apache-2.0. **Redistribution of the trained weights under Apache-2.0 is not stated explicitly by an opened source** -> listed as an open question, not an assumption in the tests; nothing is committed (model files stay out of the repo).

---

### S4. The released model archives themselves (2020 pan / presentation / processing)

**URL:** URLs of S3 point 2
**Accessed:** 2026-12-23
**Authority rank:** 3 (reference artefact, produced by the authors' pipeline: `info.txt` "package mhcflurry 1.7.0", "trained on Wed Jun 10 06:40:35 2020")
**Retrieved by:** `curl -sS -L -A Seqeron-review/1.0`; extracted with `tar xjf`.

**Key Extracted Points (all observed, scripted reads of the files):**

1. `models_class1_pan.selected.20200610.tar.bz2`: sha256 `8ad0f8ca09945889a1772f482f01d0500b6a8e38142a1882d0280c6fbc1aac61`, 164,078,746 B; extracted tree 228 MB; models in `models.combined/`: `manifest.csv` (10 models, all `allele = pan-class1`), 10 x `weights_PAN-CLASS1-1-<hash>.npz` (4.6-11.3 MB each, total about 80 MB, matching the existing XML doc "~80 MB"), `allele_sequences.csv` (14,993 data rows; 11,609 `HLA-` rows; `allele,sequence`; sequences 37 residues e.g. `HLA-A*02:01,YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA`, `HLA-B*07:02,YYSEYRNIYAQTDESNLYGLSYDDYYTWAERAYEWYA`), `percent_ranks.csv` (83,090,609 B; header `bin,<6417 alleles>`; 1002 data rows), `info.txt`, plus training/analysis files (`train_data.csv.bz2`, `frequency_matrices.csv.bz2`, ...) not needed for inference.
2. **npz structure (zip method 0 = stored, uncompressed).** Each member `array_i.npy` has magic `\x93NUMPY`, version `1.0`, header length 118, header `{'descr': '<f4', 'fortran_order': False, 'shape': (1722, 512), }` (C order, float32 little-endian). Pan model arrays: `array_0` shape `(0, 777)` (the cleared allele embedding, 0 rows), then per Dense layer a kernel `(in, out)` and bias `(out,)`.
3. **The 10 pan networks** (manifest order -> hidden `layer_sizes`, topology): `ce288787` feedforward [1024,512]; `9f7dfdd0` with-skip-connections [256,512,512]; `05734e73` feedforward [1024,1024]; `9e049de5` skip [256,512]; `24d9082b` feedforward [1024,512]; `0c7c1570` feedforward [1024,1024]; `b17c8628` skip [256,256,512]; `e33438f8` skip [256,512,512]; `3ed9fb2d` feedforward [512,512]; `8475f7a9` feedforward [1024,512]. **All 10:** `activation: tanh`, `output_activation: sigmoid`, `batch_normalization: false`, `dropout_probability: 0.5` (Keras `Dropout(rate=0.5)`: identity at inference), `locally_connected_layers: []`, `peptide_dense_layer_sizes: []`, `allele_dense_layer_sizes: []`, `peptide_allele_merge_method: concatenate`, `peptide_allele_merge_activation: ""`, `peptide_encoding: {alignment_method: left_pad_centered_right_pad, max_length: 15, vector_encoding_name: BLOSUM62}`, `allele_amino_acid_encoding: BLOSUM62`, `init: glorot_uniform`, `num_outputs: 1`, `dense_layer_l1_regularization: 1e-08` (training only).
4. **Skip-connection kernel shapes confirm the concat rule:** `[256,512,512]` -> kernels `(1722,256) (1978,512) (768,512) (512,1)`: layer 1 input = 1722 + 256 = 1978 (merged input ‖ dense_0 out); layer 2 input = 256 + 512 = 768 (dense_0 out ‖ dense_1 out); output layer input 512 (no skip).
5. `percent_ranks.csv` layout: column 0 header `bin`; row 0 has an **empty** bin cell and 0.0 CDF; then 1000 edge rows `1.0, 1.0108894722545463, ..., 49461.39154905531, 50000.0`; last row empty bin and CDF 100.0. Allele column `HLA-A*02:01` samples: edge 1.0 -> 0.0; row index 500 -> 0.942124999999999; edge 49461 -> 100.00000000000001 (CDF may exceed 100 by float noise; `transform` clips with `minimum(., 100)`).
6. `models_class1_presentation.20200611.tar.bz2`: sha256 `6193efee43e768c605b1869b1a7da2b8b89a31140f49cf45449fae17b5b7102e`, 135,359,558 B. Layout `models/`: `affinity_predictor/` (same 10 pan models, `allele_sequences.csv`, `percent_ranks.csv`, `manifest.csv`), `processing_predictor_with_flanks/` (8 models), `processing_predictor_without_flanks/` (8 models), `weights.csv`, `percent_ranks.csv` (37,055 B, columns `bin,presentation_score`), `info.txt` (mhcflurry 1.7.0, 2020-06-11). `weights.csv` content: `without_flanks: intercept -6.185912508465581, affinity_score 10.509826677443527, processing_score 3.538129433173566`; `with_flanks: -6.36100196056382, 10.535335602782537, 3.8024391032192715`.
7. **Processing networks** (`CLEAVAGE-CLASSI-*`, with flanks): hyperparameters `convolutional_filters 512, convolutional_kernel_size 17, convolutional_activation relu, dropout_rate 0.5, post_convolutional_dense_layer_sizes [16], n_flank_length 5, c_flank_length 5, flanking_averages true, peptide_max_length 15, amino_acid_encoding BLOSUM62`; Keras layers `Conv1D conv1 (relu, 512, k=17, padding same)`, `Dropout`, `Conv1D n_flank_post_0 (relu, 16, k=1)`, `Conv1D c_flank_post_0`, `Conv1D *_post_1 (tanh, 1, k=1)`, `Lambda` slicing layers, `Dense *_avg_dense (1, tanh)`, `Concatenate final`, `Dense output (1, sigmoid)`; npz arrays `(17,21,512) (512) (1,512,16) (16) (1,512,16) (16) (1,16,1) (1) (1,16,1) (1) (512,1) (1) (512,1) (1) (6,1) (1)`. Not representable in the current dense-only pack.
8. `models_class1_processing.selected.20200611.tar.bz2`: sha256 `454775669495f66930e5ca30d842e263c8bb764a0ae0f1d5596ee01e11d54c43`, 707,869,322 B (not extracted; same code path as point 7, redundant with the presentation bundle).

---

### S5. MHCflurry 2.3.0 weight release (20260928), torch-era

**URL:** https://github.com/openvax/mhcflurry/releases/download/2.3.0/models_class1_pan.selected.20260928.tar.bz2 and `..._presentation.20260928.tar.bz2`
**Accessed:** 2026-12-23
**Authority rank:** 3

**Key Extracted Points:**

1. `info.txt`: "package mhcflurry 2.3.1rc3", trained 2026-09-28. Layout `models.combined/`: 11 `weights_PAN-CLASS1-1-<hash>.npz`, `manifest.csv` (11 models), `allele_sequences.csv` and `pseudosequences.mhcflurry.39aa.csv` (**39-residue** pseudosequences, e.g. `HLA-A*01:01,YFGERAMPYQENMAHTDANTLYGIIYRDYTWVARVYRGY`), `percent_ranks.json`, `inference_export.json` (lists the selected weight files and sha256 of source/exported manifests).
2. **Weights are PyTorch-oriented:** `array_0` `(1, 819)` (allele embedding, 819 = 39 x 21), `array_1` `(1024, 1764)` for a [1024,1024] model (1764 = 945 + 819), i.e. kernels are **`(out, in)`**, the transpose of the 2020 Keras `(in, out)`. Output layer kernel `(1, 1024)`. The 2.5.45 loader (`keras_model_config._assign_keras_dense`: `w = w.T`) transposes Keras-format weights for torch, confirming the orientation difference.
3. `percent_ranks.json`: `{"format": "mhcflurry-percent-ranks-v1", "transforms": {<allele>: {...}}}` (7,798 alleles); each transform `format: "compact-log-survival-linear-v1"`, `score_transform: "log"`, 64 knots `x`/`y`, `tail_slopes`, `reference_bounds`, `reference_count 800000`, selection metadata. `compact_percent_rank_transform.py` docstring: "Approximate the background survival function in logit coordinates. ... Extreme-tail extrapolation is a modeling assumption, not an empirical percentile guarantee." (A different transform from the histogram CDF of 2020.)
4. 2026 presentation `weights.csv` (observed through the loaded predictor): `without_flanks: intercept -6.976, affinity_score 11.603340, processing_score 3.388554`; `with_flanks: -7.20294, 11.426708, 4.025857`.

---

### S6. NumPy `.npy` / `.npz` format specification

**URL:** https://raw.githubusercontent.com/numpy/numpy/main/numpy/lib/_format_impl.py (module docstring "Binary serialization", HTTP 200)
**Accessed:** 2026-12-23
**Authority rank:** 2 (official specification)

**Key Extracted Points (verbatim):**

1. "The ``.npz`` format is the standard format for persisting *multiple* NumPy arrays on disk. A ``.npz`` file is a zip file containing multiple ``.npy`` files, one for each array."
2. "The first 6 bytes are a magic string: exactly ``\x93NUMPY``." "The next 1 byte is an unsigned byte: the major version number of the file format" and "The next 1 byte ... the minor version number".
3. Version 1.0: "The next 2 bytes form a little-endian unsigned short int: the length of the header data HEADER_LEN. The next HEADER_LEN bytes form the header data ... an ASCII string which contains a Python literal expression of a dictionary. It is terminated by a newline and padded with spaces (``\x20``) to make the total of ``len(magic string) + 2 + len(length) + HEADER_LEN`` be evenly divisible by 64".
4. "The dictionary contains three keys: "descr", "fortran_order", "shape"." Keys are sorted "for convenience only ... A reader MUST NOT depend on this."
5. "Following the header comes the array data. If the dtype contains Python objects ... the data is a Python pickle of the array. Otherwise the data is the contiguous (either C- or Fortran-, depending on ``fortran_order``) bytes of the array." (A safe reader must reject object dtypes.)
6. Version 2.0: header length is "a little-endian unsigned int" (4 bytes); version 3.0: utf8 header. `_MAX_HEADER_SIZE = 10000` in the NumPy reader.
7. Observed in the released files: version 1.0, header length 118, dtype `<f4`, `fortran_order False`, zip entries stored (compress_type 0).

HDF5/Keras `.h5` is **not needed**: no `.h5` ships in any opened release (pre-1.4 allele-specific releases not inspected).

---

### S7. PyPI package `mhcnuggets` (class II candidate; metadata only)

**URL:** https://pypi.org/pypi/mhcnuggets/json
**Accessed:** 2026-12-23
**Authority rank:** 3 (metadata)
**Key Extracted Points:** version 2.4.1, licence field "Apache License", summary "MHCnuggets: Neoantigen peptide MHC binding prediction for class I and II". Its model files, format, size and redistribution terms were **not** opened -> class II weights from MHCnuggets are **not evidenced** here; the class II part of the unit is BLOCKED (see below).

---

## Oracle probe results (real mhcflurry run in this sandbox)

Environment: Python 3.13.18, fresh venv, `torch 2.16.0+cpu` (installed from `https://download.pytorch.org/whl/cpu`, wheel 223 MB), `mhcflurry 2.5.45`, `numpy 2.5.5`, `pandas 3.1.2`. Install took about 3 minutes (limit was 15). No TensorFlow. Commands: `Class1AffinityPredictor.load("<dir>/models.combined")`, `predict_to_dataframe(peptides, allele="HLA-A*02:01", include_individual_model_predictions=True, include_percentile_ranks=True, throw=False)`.

**2020 pan release (`models_class1_pan.selected.20200610`), allele `HLA-A*02:01`, ensemble IC50 (nM) / percentile:**

| Peptide | prediction (nM) | prediction_percentile |
|---|---|---|
| SIINFEKL | 11927.16048 | 6.296 |
| SLLMWITQC | 332.123124 | 1.130625 |
| NLVPMVATV | 16.570968 | 0.06075 |
| GILGFVFTL | 19.955123 | 0.097 |
| KLVALGINAV | 33.406513 | 0.223 |
| SIINFEKLX (non-standard residue) | NaN (warning "nonstandard amino acids") | NaN |

Individual models (`model_pan_0..9`, manifest order) for SIINFEKL: 11518.736361, 11800.173399, 13246.904605, 6859.731723, 13493.186448, 19375.910671, 6951.94963, 16710.110501, 11483.193759, 13524.791642.

**Independent numpy re-implementation of the C# layout** (reads the `.npz`, drops `array_0`, encodes with BLOSUM62 `left_pad_centered_right_pad`, Dense kernel `(in,out)`, tanh hidden, skip rule `concat(app[-2:])`, sigmoid output, `50000^(1-o)`; written from S2 point 5/6/7 without looking at the C#): per-model SIINFEKL = 11518.7427, 11800.1671, 13246.9058, 6859.7270, 13493.1837, 19375.9046, 6951.9564, 16710.1012, 11483.1952, 13524.7983 vs oracle above -> relative error <= 6e-7 (float32 vs float64 arithmetic). Same agreement for the other 4 peptides, e.g. SLLMWITQC 204.3738 / 279.0018 / 228.8300 / 675.3225 / 258.6752 / 607.0202 / 472.7216 / 343.2204 / 202.7472 / 358.7930 vs `model_pan_*` 204.373425 / 279.001481 / 228.830391 / 675.322289 / 258.675343 / 607.020592 / 472.721914 / 343.22041 / 202.747033 / 358.792718. **Conclusion: the C# `MHCF` v1 layout is a correct representation of the 2020 pan models.** Geometric mean check: the ensemble value is `exp(mean(log(per-model)))` (S2 point 8).

**2020 presentation release (`Class1PresentationPredictor.load("models")`, no flanks), allele `HLA-A*02:01`:**

| Peptide | affinity (nM) | processing_score | presentation_score | presentation_percentile |
|---|---|---|---|---|
| SIINFEKL | 11927.164295 | 0.26471 | 0.02069 | 11.630326 |
| SLLMWITQC | 332.122996 | 0.007344 | 0.215971 | 1.743207 |
| NLVPMVATV | 16.570969 | 0.533008 | 0.970187 | 0.018723 |
| GILGFVFTL | 19.955122 | 0.213533 | 0.897678 | 0.125516 |
| KLVALGINAV | 33.406514 | 0.155787 | 0.812582 | 0.258967 |

Hand check of the combiner for SIINFEKL: `from_ic50(11927.16) = 1 - ln(11927.16)/ln(50000) = 0.13247`; `z = -6.185913 + 10.509827*0.13247 + 3.538129*0.26471 = -3.857`; `sigmoid(z) = 0.02069` = reported `presentation_score`. (The same affinity is reproduced 11927.16 vs 11927.164 by the presentation bundle's own copy of the 10 models.)

**2026 release (`models_class1_pan.selected.20260928`, 11 models), allele `HLA-A*02:01`:** SIINFEKL 6249.061899 (percentile 7.964163), SLLMWITQC 375.315142 (1.201572), NLVPMVATV 34.716634 (0.189439), GILGFVFTL 25.841357 (0.130863), KLVALGINAV 32.828347 (0.176622). 2026 presentation bundle: affinity 6249.061165 / 375.315228 / 34.716637 / 25.841352 / 32.828349, presentation_score 0.033052 / 0.22073 / 0.89971 / 0.850049 / 0.920019.

(The probe scripts are in the scratch directory `/tmp/claude-0/s/197962553722/scratchpad/mf/` — `probe.py`, `probe2.py`, `npzcheck.py` — and are to be turned into the U2 oracle `tools/review/oracles/B29/mhc_weights_oracle.py`; not committed in U1.)

---

## U2 addendum (oracle run, 2026-12-23): observations that correct or extend the U1 recommendations

Source: `tools/review/oracles/B29/mhc_weights_oracle.py` run with mhcflurry 2.5.45 / numpy 2.5.5 / pandas 3.1.2 / torch 2.16.0+cpu (Python 3.13.18) on the sha256-verified 2020 pan archive. Outputs: `TestData/Mhcflurry/mhc_weights_{synthetic,allele_names,real}_oracle.jsonl.gz`, `mhcflurry_tiny_pack.bin`, `mhcflurry_tiny_model_dir.zip`.

1. **M10 correction (percent rank at the last edge).** `transform(x)` is `cdf[searchsorted(edges, x)]` with the left side; for `x == edges[-1]` (50000.0) the index is `len(edges)-1`, i.e. the CDF *before* the last bin, not 100. Real file, `HLA-A*02:01`: 50000.0 -> 100.00000000000001 clipped to 100 (last bin empty); `HLA-B*07:02`: 50000.0 -> 99.99999999999996 (NOT exactly 100). Only `x > edges[-1]` is guaranteed 100 (index `len(edges)` -> `cdf[-2]`, the full cumulative sum, 100 up to float noise). Synthetic 10-bin table: 50000.0 -> 98.0, 60000.0 -> 100.0.
2. **M13 correction (lowercase peptides).** The predictor upper-cases peptides first: `siinfekl` gives the same IC50 as `SIINFEKL` (11927.1589 vs 11927.1605, float noise of batch size) and percentile 6.296. Rejected (NaN): length 4, length 16, `X`, `*`.
3. **Percent-rank fallback is real.** `HLA-A*24:02` is absent from the 6,417 columns of `percent_ranks.csv` but `allele_sequences.csv` gives it the sequence of `HLA-A*24:01`; the reference returns for SIINFEKL percentile 9.652375 for both (same for `HLA-A*01:09` -> `HLA-A*01:01` 21.69375).
4. **Allele-name normalisation** (`mhcflurry.common.normalize_allele_name`, mhcgnomes): `HLA-A0201`, `HLA-A*0201`, `A*02:01`, `A0201`, `a*02:01`, whitespace-padded -> `HLA-A*02:01`; `HLA-Cw0702`, `Cw*0702` -> `HLA-C*07:02`; `HLA-A*02:01:01(:01)` -> `HLA-A*02:01` (two fields); `HLA-A*02` stays `HLA-A*02`; `HLA-A2`, `HLA-A*02:01N`, `HLA-DRB1*01:01`, `foo`, empty -> unparsable (None). With IMGT alias table (default): `HLA-C*01:01` -> `HLA-C*01:02`, `HLA-B*44:01` -> `HLA-B*44:02`; without (`use_allele_aliases=False`): unchanged. Non-HLA (`H-2-Kb` -> `H2-K*b`) is mhcgnomes-specific.
5. **Numeric agreement.** Across 105 real (peptide x allele) rows: independent float64 numpy per-model IC50 vs torch per-model IC50: max relative difference 3.2e-6; numpy geometric mean vs reference ensemble: <= 2e-7. Smallest relative distance of any oracle IC50 to a percent-rank bin edge: 3.0e-5 (an end-to-end percentile is therefore stable at a 1e-5 IC50 tolerance).
6. **Independent pack of the real models.** The oracle writes the `MHCF` v1 pack of the 10 real networks from the format specification (hash only): 80,029,068 bytes, sha256 `23268304339134557388f0e787c9431194c770e07830379ccc1c0276131056d3`. A correct C# converter must reproduce exactly these bytes (checksum trailer disabled).
7. **Presentation combiner** reproduced by plain numpy to 2e-16 relative for 5 peptides (rows `presentation` in the real oracle; the numbers need no model files).
8. **Synthetic pack validated against the existing C# loader**: `LoadWeightPack(mhcflurry_tiny_pack.bin)` gives per-network IC50 for SIINFEKL / HLA-A*02:01 of 90.72432448610334 / 26.50898459812111 / 227.62468943646712 vs oracle 90.72432448610334 / 26.50898459812111 / 227.62468943646738 (agreement 1e-15): the layout understood by the oracle writer is the one the C# reader expects.

## Stage A findings: mapping of the existing C# `LoadWeightPack` to the real models (for the lead)

| # | Aspect | Real MHCflurry 2020 pan model | C# `MhcflurryAffinityPredictor` | Verdict |
|---|---|---|---|---|
| A1 | Kernel layout | Keras `(in, out)`, C order float32 | `[inDim][outDim]` row-major | Match |
| A2 | Hidden activation | `tanh` (all 10 models; a hyperparameter) | hard-coded `Tanh` | Match for 2020; **not stored in pack** (other `activation` values, e.g. relu/silu in later hyperparameter sets, unsupported) |
| A3 | Output | `sigmoid`, `num_outputs 1`, `50000^(1-x)` | `Sigmoid`, `ToIc50` | Match |
| A4 | Batch norm | `batch_normalization: false` in all 10 | none | Match; pack cannot represent `true` (would need gamma/beta/mean/var) |
| A5 | Dropout | `Dropout(rate=0.5)` after each hidden layer | none | Match (identity at inference); Keras `rate = 1 - dropout_probability` |
| A6 | Locally connected / peptide_dense / allele_dense layers | all empty in the 10 models | none | Match; pack cannot represent them |
| A7 | Skip topology | `with-skip-connections`: `concat(densenet_layers[-2:])`, no skip into output | `appended[^2]‖appended[^1]` | Match (shapes 1978/768 verified); pack stores topology code 0/1 |
| A8 | Merge order | `concatenate([peptide_flat, allele_flat])` | peptide ‖ allele (945 + 777 = 1722) | Match |
| A9 | Allele embedding | `array_0` shape `(0,777)` (empty), alleles from `allele_sequences.csv` | pack drops it; bundled `mhcflurry.allele_sequences.csv` | Match for 2020; real file has 14,993 alleles (11,609 `HLA-`), check that the bundled table is the same data |
| A10 | Peptide encoding | `left_pad_centered_right_pad`, max 15, BLOSUM62, min length 5 | same (`PeptideMinLength 5`) | Match |
| A11 | Unknown residues | predictor rejects non `[ACDEFGHIKLMNPQRSTVWY]` peptides (NaN / `ValueError`) | `EncodePeptide` maps to `X` silently | **Mismatch in behaviour**: oracle gives NaN for `SIINFEKLX` |
| A12 | Allele name | `normalize_allele_name` (mhcgnomes), e.g. `HLA-A0201` -> `HLA-A*02:01`; fallback to alleles with an identical sequence for percent ranks | exact key lookup | Gap (documented, not a numeric mismatch) |
| A13 | Percent rank | histogram CDF per allele from `percent_ranks.csv`, `searchsorted` + clip 100 | not implemented | **Missing** (this unit item 3) |
| A14 | Presentation score | logistic regression on `from_ic50(affinity)` and processing score | not implemented | **Missing**; needs processing network (Conv1D, not a dense pack) |
| A15 | Pack-v1 first-layer check | n/a | requires `inDim == 1722` and `PseudosequenceLength = 37` | **Breaks for the 2.3.0 (2026) release**: 39-residue pseudosequence (input 1764) and `(out,in)` kernels |
| A16 | Percent-rank format | 2020: CSV histogram; 2026: JSON `compact-log-survival-linear-v1` (64 knots) | n/a | Two formats to support (or restrict the unit to the 2020 release) |
| A17 | Ensemble size | 10 (2020) / 11 (2026) | any count | Match (`LoadWeightPack` is size-agnostic) |
| A18 | Numeric tolerance | float32 weights | float32 kernel, double arithmetic | Expected agreement ~1e-6 relative vs numpy/float64; torch/Keras float32 oracle differs by ~1e-6..1e-5 relative from float64 |

---

## Documented Corner Cases and Failure Modes

### From the reference implementation (S2)

1. **Peptide length:** supported range for pan models is 5-15 inclusive; outside -> warning + `ValueError` (`throw=True`) or NaN row (`throw=False`).
2. **Non-standard residues** (including `X`, lowercase handled by the encoder but the predictor regex is uppercase-only after `.str.upper()`): NaN or `ValueError`.
3. **Unsupported allele:** `ValueError("No sequences for allele(s): ...")` or NaN.
4. **Allele without percent-rank transform:** fall back to an allele with the same pseudosequence, else error/NaN.
5. **Empty embedding:** the released pan models carry a `(0, 777)` allele embedding; the allele representation is injected at predict time. A reader must not treat the empty array as an error.
6. **CDF values slightly > 100** (e.g. 100.00000000000001) in `percent_ranks.csv`; the transform clips at 100. NaN input -> NaN output. Values below the first bin edge (1.0 nM) -> `searchsorted` index 0 -> CDF 0.0; above 50000 -> last cdf 100.
7. **Manifest `allele` column** distinguishes `pan-class1` from allele-specific models; allele-specific (pre-2.0) releases mix both and are out of scope.
8. **Degenerate/duplicate hyperparameter sets:** two models with equal architecture and different weights (e.g. 3 x [1024,512]) are legitimate; the pack must keep order and count.

### From the NumPy format (S6)

1. Object-dtype arrays are pickles: a converter must refuse them (no pickle load in production code).
2. Version 2.0/3.0 headers have a 4-byte header length; header dictionary must have exactly keys `descr, fortran_order, shape`; `fortran_order True` arrays need transposed reading.
3. Big-endian dtype strings (`>f4`) are possible in principle; released files are `<f4`.

---

## Test Datasets

### Dataset: MHCflurry 2020 pan model files

**Source:** `models_class1_pan.selected.20200610.tar.bz2` (S4), not committed.

| Parameter | Value |
|-----------|-------|
| Archive sha256 | `8ad0f8ca09945889a1772f482f01d0500b6a8e38142a1882d0280c6fbc1aac61` |
| Archive size | 164,078,746 B |
| Models | 10 (6 feedforward, 4 with-skip-connections) |
| Input width | 1722 (945 peptide + 777 allele) |
| Alleles in `allele_sequences.csv` | 14,993 rows (11,609 `HLA-`) |
| Alleles in `percent_ranks.csv` | 6,417 columns, 1,002 rows incl. 2 empty-bin rows |
| Presentation archive sha256 | `6193efee43e768c605b1869b1a7da2b8b89a31140f49cf45449fae17b5b7102e` (135,359,558 B) |
| Processing archive sha256 | `454775669495f66930e5ca30d842e263c8bb764a0ae0f1d5596ee01e11d54c43` (707,869,322 B) |
| 2.3.0 pan / presentation sha256 | `cad3f90a...05ef` / `768e3608...14db` (match `downloads.yml`) |

### Dataset: expected IC50 values (oracle, mhcflurry 2.5.45, A*02:01)

See "Oracle probe results" above. These are tool-generated values from the real model; any committed oracle file must be produced by the U2 script and must contain only these small outputs (no weights).

### Dataset: tiny synthetic pack (hand computation, no real weights)

A 2-layer pack (1722 -> 1 hidden tanh unit with all-zero kernel and bias b1 -> output kernel w2, bias b2) has output `sigmoid(w2*tanh(b1) + b2)` and IC50 `50000^(1-o)`; exact arithmetic reference for reader/forward tests that do not need the 80 MB models. (Hand-computed from S2 points 5 and 7; no external number.)

---

## Unreachable sources / BLOCKED parts

| Source / part | What was tried | Result |
|---|---|---|
| MHCflurry 2.0 paper full text | `https://pmc.ncbi.nlm.nih.gov/articles/PMC7383143/` (this id turned out to be an unrelated letter, discarded); `.../articles/pmid/32711842/` and `pubmed.ncbi.nlm.nih.gov/32711842/` (browser-verification page; curl and WebFetch); `biorxiv.org/content/10.1101/2020.01.28.923466v1.full` (error 1015; wrong id); `.../2020.03.04.977116v1.full` (HTTP 429/1015); `cell.com/article/S2405471220302398/pdf` and `cell.com/cell-systems/pdf/...` (403); `sciencedirect.com/science/article/pii/S2405471220302326` (403); `api.crossref.org` (429); europepmc (policy-blocked) | Only the abstract (via Semantic Scholar API) was read. Architecture/percentile facts come from S2-S5 (rank 3). The `SHOULD` follow-up for the lead: retry a CC-BY full-text copy later; not needed for the converter. |
| GitHub REST API (`api.github.com/repos/openvax/mhcflurry/releases`) | curl | 403 (release assets are reachable through the plain `github.com/.../releases/download/...` URLs with `-L`) |
| Model licence statement | README, LICENSE, archive contents | No explicit licence for trained weights found. Open question for the owner; nothing redistributed. |
| **Class II weights (MHC-II)** | `downloads.yml` (all versions read), README 2.0.6/2.5.45, PyPI `mhcnuggets` metadata | **BLOCKED**: MHCflurry has no class II model; MHCnuggets (Apache, class I+II) model files/format/redistribution not opened. Class II is out of the evidenced scope of this unit; needs a separate source phase. |
| Presentation / processing conversion to the pack | Sources opened (S4 points 6-7) | Evidence is complete, but the representation needs a pack format v2 (Conv1D, Lambda slicing, logistic weights) not present in the repo: a design decision for the lead, not a source gap. |
| TensorFlow-based oracle | Not attempted (TF not needed: mhcflurry 2.5.45 loads Keras-format 2020 `.npz` via torch) | n/a |

---

## Assumptions

None required for the evidenced scope. Every behaviour listed above was read from source code or observed from the real files/oracle. Items that are decisions rather than assumptions (and must be settled in the TestSpec, not guessed):

1. **Open question (not an ASSUMPTION): release scope.** Support the 2020 (Keras-orientation, 37-aa) release first; 2.3.0 (torch-orientation, 39-aa, JSON percent ranks) needs pack v2. Both are fully specified by S4/S5.
2. **Open question: redistribution licence of weights** (S3 point 5). The unit keeps weights out of the repo regardless.

(ASSUMPTION count: 0.)

---

## Recommendations for Test Coverage

### MUST

1. **M1 npz reader, header:** read `array_i.npy` members of a (generated, tiny) `.npz`: magic `\x93NUMPY`, version 1.0, header-length, dict keys `descr/fortran_order/shape`, `<f4`, C order; shape and values round-trip. — Evidence: S6 points 2-5, S4 point 2.
2. **M2 npz reader, rejects:** object dtype (pickle), non-`<f4` descr when float32 is required, truncated data, bad magic, zero-size array `(0,777)` accepted. — Evidence: S6 point 5, S4 point 2, S2 corner case 5.
3. **M3 manifest reader:** `manifest.csv` with columns `model_name,allele,config_json`; `config_json` -> `hyperparameters.topology`, `layer_sizes`, `activation`, `output_activation`, `batch_normalization`, `locally_connected_layers`, `peptide_dense_layer_sizes`, `allele_dense_layer_sizes`, `peptide_encoding`; models with unsupported hyperparameters (batch norm true, non-empty LC/dense-peptide/allele-dense, merge != concatenate, activation not tanh) are rejected with a clear error, never silently mis-converted. — Evidence: S2 point 5, S4 point 3, finding A2/A4/A6.
4. **M4 layer mapping 2020 pan:** for feedforward `[1024,512]` kernels `(1722,1024) (1024,512) (512,1)` map to pack layers in `(in,out)` order, biases follow; skip `[256,512,512]` kernels `(1722,256) (1978,512) (768,512) (512,1)`; `array_0` dropped. — Evidence: S4 points 2-4.
5. **M5 shape validation:** skip-topology shape rule `in_i = out_{i-1} + out_{i-2}` (first: `1722 + 256`), feedforward `in_i = out_{i-1}`, first input 1722 (37 x 21 + 945), output `(n,1)`. — Evidence: S4 point 4, S2 point 5.
6. **M6 pack writer/reader round trip:** write then `LoadWeightPack` yields identical weights (float32 bit-exact) and identical ensemble IC50; checksum/manifest tampering (flip one byte) is detected by the validator. — Evidence: existing format doc (`MHCF` v1) + exact arithmetic; checksum design is the unit's own (sha256 algorithm per FIPS 180-4; test with a known-answer vector `sha256("abc") = ba7816bf...15ad`).
7. **M7 end-to-end vs oracle (needs the real files; marked "requires external data", documented in the hand-off, never silently skipped):** ensemble IC50 for the 5 peptides x `HLA-A*02:01` equals the oracle values (SIINFEKL 11927.16048, SLLMWITQC 332.123124, NLVPMVATV 16.570968, GILGFVFTL 19.955123, KLVALGINAV 33.406513) within relative 1e-4 (float32 vs double, observed <= 6e-7 for per-model values). — Evidence: Oracle probe results.
8. **M8 per-model agreement:** each of the 10 per-model IC50s equals `model_pan_i` (manifest order preserved). — Evidence: Oracle probe results.
9. **M9 percent-rank CSV reader:** parse `bin,<alleles>` layout with empty first/last bin cells; build CDF `[0, 0, cumsum..., 100]`; `transform` = `cdf[searchsorted(edges, x)]` clipped at 100; NaN -> NaN. Oracle value: `HLA-A*02:01` IC50 11927.16048 -> 6.296; 332.123124 -> 1.130625; 16.570968 -> 0.06075; 19.955123 -> 0.097; 33.406513 -> 0.223. — Evidence: S2 point 10, S4 point 5, oracle table.
10. **M10 percent-rank boundaries:** x <= 1.0 -> 0.0 (index 0/1); x >= 50000 -> 100; result never > 100 although stored CDF may be 100.00000000000001. — Evidence: S2 point 10, S4 point 5.
11. **M11 geometric-mean ensemble:** `exp(mean(log(ic50_i)))`; single-model ensemble equals that model. — Evidence: S2 point 8.
12. **M12 presentation combiner (if included):** `sigmoid(intercept + a*from_ic50(aff) + p*proc)` with `weights.csv` row `without_flanks`; SIINFEKL aff 11927.164295, proc 0.26471 -> 0.02069 (oracle 0.02069); `from_ic50` clipped to [0,1] with `max(ic50,1e-12)`. — Evidence: S2 point 12, S4 point 6, hand check.
13. **M13 input validation parity:** peptide length 4 and 16 rejected; peptide with `X` or lowercase/non-standard residue -> rejected (oracle: NaN), documented as a deliberate difference from the lenient `EncodePeptide`. — Evidence: S2 point 9, finding A11.

### SHOULD

1. **S1 `allele_sequences.csv` reader:** header `allele,sequence`, 37-residue length check, duplicates handling; 2020 file `HLA-A*02:01 -> YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA`. — Evidence: S4 point 1.
2. **S2 equal-sequence fallback for percent ranks** (alleles with identical pseudosequence). — Evidence: S2 point 11.
3. **S3 2.3.0 release detection:** a 39-residue table or `(out,in)` kernels or `percent_ranks.json` is reported as "unsupported release (needs pack v2)" rather than mis-read. — Evidence: S5.
4. **S4 archive checksum check:** verify the downloaded archive sha256 against the catalogue values (2.3.0 values from `downloads.yml`; 2020 values recorded here). — Evidence: S3 point 3, S4.
5. **S5 `weights.csv` reader** (rows `without_flanks`/`with_flanks`, columns `intercept,affinity_score,processing_score`). — Evidence: S4 point 6.
6. **S6 `info.txt` provenance** is carried into the pack manifest (package version, date). — Evidence: S4/S5 `info.txt`.

### COULD

1. **C1 percent-rank JSON (`compact-log-survival-linear-v1`) reader** for 2.3.0. — Rationale: fully specified by S5 point 3 plus `compact_percent_rank_transform.py`, larger scope.
2. **C2 Conv1D processing network** forward pass (pack v2). — Rationale: S4 point 7; large; presentation oracle available.
3. **C3 2.3.0 pan end-to-end** vs oracle (SIINFEKL 6249.061899 etc.). — Rationale: oracle ready, needs pack v2 + 39-aa table.
4. **C4 MCP/handle variant** for passing the pack as a workspace handle. — Rationale: README/IMPLEMENT_PROCESS U7.
5. **C5 timing/size sanity:** converted 2020 pan pack about 80 MB float32 (10 networks, sum of kernels). — Rationale: S4 point 1 (derived, not a published number).

---

## References

1. O'Donnell TJ, Rubinsteyn A, Laserson U (2020). MHCflurry 2.0: Improved Pan-Allele Prediction of MHC Class I-Presented Peptides by Incorporating Antigen Processing. *Cell Systems* 11(1):42-48.e7. https://doi.org/10.1016/j.cels.2020.06.010 (abstract only opened)
2. O'Donnell T, Rubinsteyn A, Bonsack M, Riemer AB, Laserson U, Hammerbacher J (2018). MHCflurry: Open-Source Class I MHC Binding Affinity Prediction. *Cell Systems*. https://doi.org/10.1016/j.cels.2018.05.014 (cited by the README; not opened)
3. MHCflurry source (Apache-2.0), PyPI: https://pypi.org/project/mhcflurry/ ; repository https://github.com/openvax/mhcflurry (raw: https://raw.githubusercontent.com/openvax/mhcflurry/master/mhcflurry/downloads.yml)
4. MHCflurry model download documentation: https://openvax.github.io/mhcflurry/model_downloads.html
5. Model archives: https://github.com/openvax/mhcflurry/releases/download/pre-2.0/models_class1_pan.selected.20200610.tar.bz2 ; .../pre-2.0/models_class1_presentation.20200611.tar.bz2 ; .../pre-2.0/models_class1_processing.selected.20200611.tar.bz2 ; .../2.3.0/models_class1_pan.selected.20260928.tar.bz2 ; .../2.3.0/models_class1_presentation.20260928.tar.bz2
6. NumPy `.npy`/`.npz` format: https://raw.githubusercontent.com/numpy/numpy/main/numpy/lib/_format_impl.py (documentation: https://numpy.org/doc/stable/reference/generated/numpy.lib.format.html)
7. PyTorch CPU wheel index (oracle install): https://download.pytorch.org/whl/cpu
8. MHCnuggets (class II candidate, metadata only): https://pypi.org/project/mhcnuggets/
9. Semantic Scholar record (abstract source): https://api.semanticscholar.org/graph/v1/paper/DOI:10.1016/j.cels.2020.06.010

---

## Change History

- **2026-12-23**: Initial documentation (phase U1, sources and oracle feasibility).
