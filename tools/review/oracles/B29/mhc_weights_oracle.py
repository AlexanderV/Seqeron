#!/usr/bin/env python3
"""MHC-WEIGHTS-001 oracle: independent expectations for the MHCflurry model-pack reader/converter/validator.

Research-grade, alpha, not for clinical or diagnostic use. Independent of the C# code (nothing here reads C#).

Sub-commands
  synthetic  Builds, from the published formulas only (plain NumPy, no mhcflurry network code), a tiny synthetic
             MHCflurry-2020-style model directory and the matching repo weight pack, and the expected values:
               - <out>/mhcflurry_tiny_model_dir.zip   manifest.csv (model_name,allele,config_json with a Keras-style
                 network_json), weights_*.npz (numpy.savez, array_0 = empty (0,777) embedding, then kernel/bias per
                 Dense layer), allele_sequences.csv, percent_ranks.csv, info.txt;
               - <out>/mhcflurry_tiny_pack.bin        the 'MHCF' v1 weight pack written from the format specification
                 (little-endian: "MHCF", int32 version=1, int32 networkCount; per network int32 topology
                 (0 feedforward, 1 with-skip-connections), int32 denseLayerCount; per layer int32 inDim, int32 outDim,
                 inDim*outDim float32 kernel row-major (in,out), outDim float32 bias) -- written with struct.pack from
                 that specification (the C# LoadWeightPack docstring), not from any C# code;
               - <out>/mhc_weights_synthetic_oracle.jsonl.gz  expected values: per-layer outputs (tanh hidden, sigmoid
                 output), IC50 = 50000^(1-y), geometric-mean ensemble, percent-rank transform
                 cdf[searchsorted(edges,x)] clipped to 100, npz structure, hyperparameter accept/reject cases,
                 sha256 of pack / checksum trailer (known-answer sha256('abc')).
  names      Runs the REAL mhcflurry.common.normalize_allele_name (mhcgnomes) on a list of raw allele names.
               - <out>/mhc_weights_allele_names_oracle.jsonl.gz
  real       Runs the REAL mhcflurry (Class1AffinityPredictor, Class1PresentationPredictor) on the downloaded
             2020 pan release (models_class1_pan.selected.20200610, verified by sha256) for peptides x alleles, builds
             the pack of the real models independently (hashing only, ~80 MB, not written unless --pack-out) and
             records everything small. Output: <out>/mhc_weights_real_oracle.jsonl.gz  (REQUIRES EXTERNAL DATA when
             consumed: the 164 MB archive is never committed).

Sources: MHCflurry 2.5.45 (PyPI, Apache-2.0) class1_affinity_predictor.py / class1_neural_network.py (make_network) /
encodable_sequences.py / amino_acid.py / regression_target.py / histogram_percent_rank_transform.py /
ensemble_centrality.py; NumPy .npz format (numpy/lib/_format_impl.py); FIPS 180-4 (SHA-256).
Records the exact versions of python, numpy, pandas, torch, mhcflurry in every output (row kind 'meta').

Usage (venv with `pip install mhcflurry==2.5.45 torch` from the CPU wheel index):
  python -I mhc_weights_oracle.py synthetic --out <TestData/Mhcflurry dir>
  python -I mhc_weights_oracle.py names     --out <TestData/Mhcflurry dir>
  python -I mhc_weights_oracle.py real --archive <models_class1_pan.selected.20200610.tar.bz2> --work <empty dir>
         [--presentation-archive <models_class1_presentation.20200611.tar.bz2>] --out <TestData/Mhcflurry dir>
"""
import argparse, csv, gzip, hashlib, io, json, math, os, struct, sys, tarfile, zipfile

import numpy as np

ARCHIVE_SHA256 = "8ad0f8ca09945889a1772f482f01d0500b6a8e38142a1882d0280c6fbc1aac61"
PRES_ARCHIVE_SHA256 = "6193efee43e768c605b1869b1a7da2b8b89a31140f49cf45449fae17b5b7102e"
AA = "ACDEFGHIKLMNPQRSTVWYX"  # mhcflurry.amino_acid.AMINO_ACIDS: sorted 20 + X
MAXLEN = 15
PSEUDO_LEN = 37
INPUT_DIM = 3 * MAXLEN * 21 + PSEUDO_LEN * 21  # 945 + 777 = 1722
A0201 = "YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA"
B0702 = "YYSEYRNIYAQTDESNLYGLSYDDYYTWAERAYEWYA"
PEPTIDES = ["SIINFEKL", "SLLMWITQC", "NLVPMVATV", "GILGFVFTL", "KLVALGINAV", "ACDEF", "ACDEFGHIKLMNPQR"]


# ----------------------------------------------------------------------------- shared helpers
def versions():
    v = {"python": sys.version.split()[0], "numpy": np.__version__}
    for m in ("pandas", "torch", "mhcflurry"):
        try:
            v[m] = __import__(m).__version__
        except Exception:  # not installed in the synthetic-only environment
            v[m] = None
    return v


def blosum62():
    """BLOSUM62 21x21 in AA order (raw integers, no scaling) -- from the reference package."""
    from mhcflurry.amino_acid import BLOSUM62_MATRIX, AMINO_ACIDS
    assert "".join(AMINO_ACIDS) == AA
    return BLOSUM62_MATRIX.loc[list(AA), list(AA)].values.astype(np.float64)


def encode_peptide(b62, p):
    """encodable_sequences.left_pad_centered_right_pad + BLOSUM62 vector encoding (3*15 positions, X padded)."""
    n, idx = len(p), {a: i for i, a in enumerate(AA)}
    lay = [idx["X"]] * (3 * MAXLEN)
    off = MAXLEN + (MAXLEN - n) // 2
    for i, c in enumerate(p):
        lay[i] = idx[c]
        lay[3 * MAXLEN - n + i] = idx[c]
        lay[off + i] = idx[c]
    return b62[lay].reshape(-1)


def encode_allele(b62, s):
    idx = {a: i for i, a in enumerate(AA)}
    return b62[[idx[c] for c in s]].reshape(-1)


def forward(layers, skip, x):
    """Plain-numpy forward pass of one network. Returns (raw sigmoid output, [hidden/output activations])."""
    ks = [k.astype(np.float64) for k, _ in layers]
    bs = [b.astype(np.float64) for _, b in layers]
    cur, app, outs = x, [], []
    for i in range(len(ks) - 1):
        if skip:
            app.append(cur)
            inp = np.concatenate(app[-2:]) if len(app) > 1 else app[0]  # densenet_layers[-2:]
        else:
            inp = cur
        cur = np.tanh(inp @ ks[i] + bs[i])
        outs.append(cur.tolist())
    z = (cur @ ks[-1] + bs[-1])[0]
    y = 1.0 / (1.0 + math.exp(-z))
    outs.append([y])
    return y, outs


def to_ic50(y):
    return 50000.0 ** (1.0 - y)


def write_pack(fh, nets):
    """'MHCF' v1 pack from the format specification. nets = [(skip: bool, [(kernel(in,out) f32, bias f32), ...])]"""
    fh.write(b"MHCF")
    fh.write(struct.pack("<ii", 1, len(nets)))
    for skip, layers in nets:
        fh.write(struct.pack("<ii", 1 if skip else 0, len(layers)))
        for k, b in layers:
            fh.write(struct.pack("<ii", k.shape[0], k.shape[1]))
            fh.write(np.ascontiguousarray(k, dtype="<f4").tobytes())
            fh.write(np.ascontiguousarray(b, dtype="<f4").tobytes())


class HashingSink:
    def __init__(self):
        self.h, self.n = hashlib.sha256(), 0

    def write(self, b):
        self.h.update(b)
        self.n += len(b)


def percent_cdf_fit(values, edges):
    """histogram_percent_rank_transform.fit: cdf = [0, 0, cumsum(hist*100/sum), 100]."""
    hist, _ = np.histogram(values, bins=edges)
    cdf = np.ones(len(hist) + 3) * np.nan
    cdf[0] = 0.0
    cdf[1] = 0.0
    cdf[-1] = 100.0
    cdf[2:-1] = np.cumsum(hist * 100.0 / np.sum(hist))
    return cdf


def percent_transform(edges, cdf, x):
    """transform: cdf[searchsorted(edges, x)] clipped to 100 (NaN in -> NaN out)."""
    x = np.asarray(x, dtype=float)
    out = np.minimum(cdf[np.searchsorted(edges, x)], 100.0)
    return np.where(np.isnan(x), np.nan, out)


def write_rows(path, rows):
    with gzip.GzipFile(filename="", mode="wb", fileobj=open(path, "wb"), mtime=0) as g:
        for r in rows:
            g.write((json.dumps(r, sort_keys=True, separators=(",", ":")) + "\n").encode())
    print("wrote", path, os.path.getsize(path), "bytes", len(rows), "rows")


def num(x):
    """JSON-safe float (NaN -> null)."""
    return None if x is None or (isinstance(x, float) and math.isnan(x)) else float(x)


# ----------------------------------------------------------------------------- synthetic
def keras_network_json(layer_sizes, skip, dropout=True, extra_layer=None):
    """A Keras-2.3.1-style network_json (the subset of keys the reader must look at), built from make_network's
    description in class1_neural_network.py: peptide Input(45,21) -> Flatten; allele Embedding -> Flatten; Concatenate;
    per layer [Concatenate of the last two if skip and i>=1] Dense(tanh) [Dropout]; Dense 'output' (sigmoid)."""
    L = []

    def add(name, cls, cfg, inbound):
        L.append({"name": name, "class_name": cls, "config": dict(cfg, name=name),
                  "inbound_nodes": [[[n, 0, 0, {}] for n in inbound]] if inbound else []})

    add("allele", "InputLayer", {"batch_input_shape": [None, 1], "dtype": "float32"}, [])
    add("peptide", "InputLayer", {"batch_input_shape": [None, 45, 21], "dtype": "float32"}, [])
    add("allele_representation", "Embedding", {"input_dim": 0, "output_dim": 777, "trainable": False}, ["allele"])
    add("flattened_0", "Flatten", {}, ["peptide"])
    add("allele_flat", "Flatten", {}, ["allele_representation"])
    add("allele_peptide_merged", "Concatenate", {"axis": -1}, ["flattened_0", "allele_flat"])
    seen = ["allele_peptide_merged"]
    cur = "allele_peptide_merged"
    for i, n in enumerate(layer_sizes):
        if skip and i >= 1:
            add("concatenate_%d" % i, "Concatenate", {"axis": -1}, seen[-2:])
            cur = "concatenate_%d" % i
        add("dense_%d" % i, "Dense", {"units": n, "activation": "tanh", "use_bias": True}, [cur])
        cur = "dense_%d" % i
        if dropout:
            add("dropout_%d" % i, "Dropout", {"rate": 0.5}, [cur])
            cur = "dropout_%d" % i
        seen.append(cur)
    if extra_layer:
        add(extra_layer[0], extra_layer[1], extra_layer[2], [cur])
        cur = extra_layer[0]
    add("output", "Dense", {"units": 1, "activation": "sigmoid", "use_bias": True}, [cur])
    return {"class_name": "Model", "keras_version": "2.3.1", "backend": "tensorflow",
            "config": {"name": "predictor", "layers": L, "input_layers": [["allele", 0, 0], ["peptide", 0, 0]],
                       "output_layers": [["output", 0, 0]]}}


def hyperparameters(layer_sizes, skip, over=None):
    h = {"activation": "tanh", "allele_amino_acid_encoding": "BLOSUM62", "allele_dense_layer_sizes": [],
         "batch_normalization": False, "dropout_probability": 0.5, "layer_sizes": list(layer_sizes),
         "locally_connected_layers": [], "num_outputs": 1, "output_activation": "sigmoid",
         "peptide_allele_merge_activation": "", "peptide_allele_merge_method": "concatenate",
         "peptide_dense_layer_sizes": [],
         "peptide_encoding": {"alignment_method": "left_pad_centered_right_pad", "max_length": 15,
                              "vector_encoding_name": "BLOSUM62"},
         "topology": "with-skip-connections" if skip else "feedforward"}
    h.update(over or {})
    return h


def config_json(layer_sizes, skip, hyper_over=None, net_json=None, drop_keys=()):
    h = hyperparameters(layer_sizes, skip, hyper_over)
    for k in drop_keys:
        h.pop(k, None)
    nj = net_json if net_json is not None else keras_network_json(layer_sizes, skip, h.get("dropout_probability", 0.5) > 0)
    return {"hyperparameters": h, "network_json": nj if isinstance(nj, str) else json.dumps(nj),
            "network_weights": None, "fit_info": [{"epochs": 1}]}


def cmd_synthetic(a):
    b62 = blosum62()
    rng = np.random.default_rng(20260101)
    specs = [(False, [3, 2]), (True, [3, 2]), (False, [2])]  # (skip, hidden layer sizes)
    nets, npz_arrays = [], []
    for skip, hidden in specs:
        dims, layers = [INPUT_DIM], []
        for i, n in enumerate(hidden):
            if skip:
                din = INPUT_DIM if i == 0 else (INPUT_DIM + hidden[0] if i == 1 else hidden[i - 2] + hidden[i - 1])
            else:
                din = dims[-1]
            k = (rng.standard_normal((din, n)) * 0.01).astype(np.float32)
            b = (rng.standard_normal(n) * 0.1).astype(np.float32)
            layers.append((k, b))
            dims.append(n)
        k = (rng.standard_normal((hidden[-1], 1)) * 0.8).astype(np.float32)
        b = (rng.standard_normal(1) * 0.3).astype(np.float32)
        layers.append((k, b))
        nets.append((skip, layers))
    # npz arrays: array_0 = cleared allele embedding (0,777), then kernel,bias per Dense layer (Keras get_weights order)
    names = ["PAN-CLASS1-1-%016x" % (0xA11CE000 + i) for i in range(len(nets))]
    pack = io.BytesIO()
    write_pack(pack, nets)
    pack_bytes = pack.getvalue()
    assert len(pack_bytes) < 100_000, len(pack_bytes)

    # ---- model directory (zip, stored) ------------------------------------------------------------
    alleles = {"HLA-A*02:01": A0201, "HLA-A*02:09": A0201, "HLA-B*07:02": B0702,
               "HLA-A*01:01": A0201[:-1] + "G"}  # synthetic pseudosequence (no equal-sequence donor)
    edges = to_ic50(np.linspace(1.0, 0.0, 11))  # 11 bin edges, IC50 1.0 .. 50000.0 (default bins, shortened)
    prng = np.random.default_rng(7)
    fit_vals = {"HLA-A*02:01": np.clip(np.exp(prng.normal(math.log(1500), 1.5, 300)), 1.0, 50000.0),
                "HLA-B*07:02": np.clip(np.exp(prng.normal(math.log(4000), 1.2, 300)), 1.0, 50000.0)}
    cdfs = {al: percent_cdf_fit(v, edges) for al, v in fit_vals.items()}
    manifest = io.StringIO()
    w = csv.writer(manifest, lineterminator="\n")
    w.writerow(["model_name", "allele", "config_json"])
    for (skip, layers), nm, (_, hidden) in zip(nets, names, specs):
        w.writerow([nm, "pan-class1", json.dumps(config_json(hidden, skip))])
    pr = io.StringIO()
    pw = csv.writer(pr, lineterminator="\n")
    pw.writerow(["bin"] + list(cdfs))
    pw.writerow([""] + [repr(float(cdfs[al][0])) for al in cdfs])
    for i, e in enumerate(edges):
        pw.writerow([repr(float(e))] + [repr(float(cdfs[al][i + 1])) for al in cdfs])
    pw.writerow([""] + [repr(float(cdfs[al][-1])) for al in cdfs])
    seqcsv = "allele,sequence\n" + "".join("%s,%s\n" % (k, v) for k, v in alleles.items())
    info = "trained on\tSYNTHETIC (Seqeron MHC-WEIGHTS-001 oracle)\npackage   \tmhcflurry 1.7.0 (layout only)\nhostname  \tn/a\nuser      \tn/a\n"
    zp = os.path.join(a.out, "mhcflurry_tiny_model_dir.zip")
    with zipfile.ZipFile(zp, "w", zipfile.ZIP_DEFLATED) as z:
        def put(name, data):
            zi = zipfile.ZipInfo("models.combined/" + name, date_time=(2026, 1, 1, 0, 0, 0))
            zi.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(zi, data)
        put("manifest.csv", manifest.getvalue())
        put("allele_sequences.csv", seqcsv)
        put("percent_ranks.csv", pr.getvalue())
        put("info.txt", info)
        for (skip, layers), nm in zip(nets, names):
            buf = io.BytesIO()
            arrs = [np.zeros((0, 777), dtype="<f4")] + [x for kb in layers for x in kb]
            np.savez(buf, **{"array_%d" % i: x for i, x in enumerate(arrs)})
            put("weights_%s.npz" % nm, buf.getvalue())
    with open(os.path.join(a.out, "mhcflurry_tiny_pack.bin"), "wb") as f:
        f.write(pack_bytes)

    # ---- expected values -------------------------------------------------------------------------
    rows = [{"kind": "meta", "oracle": "mhc_weights_oracle.py synthetic", "versions": versions(),
             "pack_bytes": len(pack_bytes), "pack_sha256": hashlib.sha256(pack_bytes).hexdigest(),
             "checksum_trailer_hex": (b"MHCS" + hashlib.sha256(pack_bytes).digest()).hex(),
             "sha256_abc": hashlib.sha256(b"abc").hexdigest(), "model_names": names,
             "note": "synthetic weights, rng seed 20260101, N(0,0.01) kernels / N(0,0.1) hidden bias / N(0,0.8) out kernel"}]
    for i, ((skip, layers), nm) in enumerate(zip(nets, names)):
        rows.append({"kind": "network", "index": i, "model_name": nm, "skip": skip,
                     "layer_shapes": [list(k.shape) for k, _ in layers],
                     "layer_sizes": [int(k.shape[1]) for k, _ in layers[:-1]],
                     "npz_shapes": [[0, 777]] + [list(x.shape) for kb in layers for x in kb],
                     "kernel_sum": [float(np.sum(k.astype(np.float64))) for k, _ in layers],
                     "bias_sum": [float(np.sum(b.astype(np.float64))) for _, b in layers]})
    for al in ("HLA-A*02:01", "HLA-B*07:02"):
        for p in PEPTIDES:
            x = np.concatenate([encode_peptide(b62, p), encode_allele(b62, alleles[al])])
            assert x.shape[0] == INPUT_DIM
            per, ic = [], []
            for skip, layers in nets:
                y, outs = forward(layers, skip, x)
                per.append({"raw": y, "ic50": to_ic50(y), "layer_outputs": outs})
                ic.append(to_ic50(y))
            gm = math.exp(sum(math.log(v) for v in ic) / len(ic))
            rows.append({"kind": "predict", "allele": al, "pseudosequence": alleles[al], "peptide": p,
                         "networks": per, "ensemble_ic50": gm,
                         "percentile": float(percent_transform(edges, cdfs[al], [gm])[0]), "ensemble_ic50_numpy": float(np.exp(np.mean(np.log(ic))))})
    # percent-rank table + transform expectations
    probes = [float("nan"), 0.5, 1.0, 1.0001, float(edges[1]), float(edges[2]), 7.3, 50.0, 332.1, 1000.0, 11927.2,
              float(edges[9]), 49999.0, 50000.0, 60000.0]
    for al, cdf in cdfs.items():
        res = percent_transform(edges, cdf, probes)
        # cross-check against the reference class when mhcflurry is importable
        try:
            from mhcflurry.histogram_percent_rank_transform import HistogramPercentRankTransform
            t = HistogramPercentRankTransform.from_series(__import__("pandas").Series(
                list(cdf), index=[float("nan")] + list(edges) + [float("nan")]))
            ref = t.transform(np.asarray(probes))
            assert np.allclose(np.nan_to_num(ref, nan=-1), np.nan_to_num(res, nan=-1), rtol=0, atol=0), (ref, res)
            xref = "mhcflurry HistogramPercentRankTransform agrees exactly"
        except ImportError:
            xref = "mhcflurry not importable; formula only"
        rows.append({"kind": "percent_rank", "allele": al, "edges": [float(e) for e in edges],
                     "cdf": [float(c) for c in cdf],
                     "probes": [{"x": num(x), "pct": num(float(r))} for x, r in zip(probes, res)], "cross_check": xref})
    # a stored CDF value slightly above 100 must be clipped
    clip_edges, clip_cdf = [1.0, 10.0, 100.0], [0.0, 0.0, 50.0, 100.00000000000001, 100.0]
    rows.append({"kind": "percent_clip", "edges": clip_edges, "cdf": clip_cdf, "x": 150.0,
                 "expected": float(percent_transform(np.asarray(clip_edges), np.asarray(clip_cdf), [150.0])[0]),
                 "note": "searchsorted index 3 -> cdf[3]=100.00000000000001 -> clipped to 100"})
    # equal-pseudosequence fallback: A*02:09 has no transform, same sequence as A*02:01
    rows.append({"kind": "percent_fallback", "allele": "HLA-A*02:09", "same_sequence_as": "HLA-A*02:01",
                 "x": 332.1, "expected": float(percent_transform(edges, cdfs["HLA-A*02:01"], [332.1])[0]),
                 "no_donor_allele": "HLA-A*01:01", "no_donor_expected": None,
                 "note": "reference: percentile_ranks falls back to an allele with identical pseudosequence, else error/NaN"})
    # peptide validity (predictor semantics): length 5..15, [ACDEFGHIKLMNPQRSTVWY]+
    # lowercase is valid: the reference upper-cases peptides first (observed in the real oracle, row affinity_invalid siinfekl)
    for p, ok in [("ACDE", False), ("ACDEF", True), ("ACDEFGHIKLMNPQR", True), ("ACDEFGHIKLMNPQRS", False),
                  ("SIINFEKLX", False), ("siinfekl", True), ("", False), ("SIINFEKL*", False), ("SIINFEKL", True)]:
        rows.append({"kind": "peptide_valid", "peptide": p, "valid": ok})
    # hyperparameter accept / reject cases (pack-representability, Evidence A2-A6)
    def case(name, expect, cj, why):
        rows.append({"kind": "config_case", "name": name, "expect": expect, "config_json": json.dumps(cj), "why": why})
    case("ff_ok", "accept", config_json([3, 2], False), "baseline 2020 pan feedforward")
    case("skip_ok", "accept", config_json([3, 2], True), "baseline 2020 pan skip")
    case("dropout_zero_ok", "accept", config_json([3, 2], False, {"dropout_probability": 0.0}), "no Dropout layers (make_network: dropout only if >0)")
    for name, over, why in [
            ("batch_norm", {"batch_normalization": True}, "A4: pack has no gamma/beta/mean/var"),
            ("relu", {"activation": "relu"}, "A2: pack hard-codes tanh"),
            ("output_linear", {"output_activation": "linear"}, "A3: pack hard-codes sigmoid"),
            ("locally_connected", {"locally_connected_layers": [{"filters": 8, "activation": "tanh", "kernel_size": 3}]}, "A6"),
            ("peptide_dense", {"peptide_dense_layer_sizes": [16]}, "A6"),
            ("allele_dense", {"allele_dense_layer_sizes": [8]}, "A6"),
            ("merge_multiply", {"peptide_allele_merge_method": "multiply"}, "A8: only concatenate"),
            ("merge_activation", {"peptide_allele_merge_activation": "tanh"}, "A8"),
            ("pad_middle", {"peptide_encoding": {"alignment_method": "pad_middle", "max_length": 15, "vector_encoding_name": "BLOSUM62"}}, "A10"),
            ("max_length_12", {"peptide_encoding": {"alignment_method": "left_pad_centered_right_pad", "max_length": 12, "vector_encoding_name": "BLOSUM62"}}, "A10"),
            ("one_hot_peptide", {"peptide_encoding": {"alignment_method": "left_pad_centered_right_pad", "max_length": 15, "vector_encoding_name": "one-hot"}}, "A10"),
            ("one_hot_allele", {"allele_amino_acid_encoding": "one-hot"}, "A9"),
            ("two_outputs", {"num_outputs": 2}, "A3"),
            ("unknown_topology", {"topology": "resnet"}, "A7"),
            ("no_layers", {"layer_sizes": []}, "pack needs >=1 hidden layer")]:
        case(name, "reject", config_json([3, 2], False, over), why)
    case("batch_norm_layer_only", "reject", config_json([3, 2], False, net_json=keras_network_json([3, 2], False, extra_layer=("bn", "BatchNormalization", {}))), "network_json carries a BatchNormalization layer")
    case("conv1d_layer", "reject", config_json([3, 2], False, net_json=keras_network_json([3, 2], False, extra_layer=("conv", "Conv1D", {"filters": 4, "kernel_size": 3}))), "A6/processing: Conv1D is not a dense pack layer")
    case("units_mismatch", "reject", config_json([3, 2], False, net_json=keras_network_json([4, 2], False)), "network_json Dense units disagree with hyperparameters.layer_sizes")
    case("hidden_activation_in_json", "reject", config_json([3, 2], False, net_json=json.loads(json.dumps(keras_network_json([3, 2], False)).replace('"tanh"', '"relu"', 1))), "network_json Dense activation relu")
    case("malformed_network_json", "reject", config_json([3, 2], False, net_json="{not json"), "malformed JSON")
    case("missing_topology", "reject", config_json([3, 2], False, drop_keys=("topology",)), "required hyperparameter absent")
    rows.append({"kind": "npz_reject", "name": "object_dtype", "note": "pickled object array must be refused (S6 point 5)"})
    write_rows(os.path.join(a.out, "mhc_weights_synthetic_oracle.jsonl.gz"), rows)


# ----------------------------------------------------------------------------- names
NAMES = ["HLA-A*02:01", "HLA-A0201", "HLA-A*0201", "A*02:01", "A0201", "a*02:01", "HLA-A2", "HLA-A*02", "HLA-A*02:01:01",
         "HLA-A*02:01:01:01", "HLA-A*02:01N", "HLA-B*07:02", "B0702", "HLA-B*57:01", "HLA-C*07:02", "HLA-Cw0702", "Cw*0702",
         "HLA-C*01:01", "HLA-E*01:01", "HLA-G*01:01", "HLA-DRB1*01:01", "H-2-Kb", "  HLA-A*02:01 ", "HLA-A*02:01 ", "foo", "", "HLA-A*99:99",
         "HLA-A*24:02", "HLA-B*44:01", "HLA-A*68:01"]


def cmd_names(a):
    from mhcflurry.common import normalize_allele_name
    rows = [{"kind": "meta", "oracle": "mhc_weights_oracle.py names", "versions": versions(),
             "function": "mhcflurry.common.normalize_allele_name(raw, raise_on_error=False)"}]
    for n in NAMES:
        rows.append({"kind": "allele_name", "raw": n, "normalized": normalize_allele_name(n, raise_on_error=False),
                     "normalized_no_alias": normalize_allele_name(n, raise_on_error=False, use_allele_aliases=False)})
    write_rows(os.path.join(a.out, "mhc_weights_allele_names_oracle.jsonl.gz"), rows)


# ----------------------------------------------------------------------------- real
def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


REAL_ALLELES = ["HLA-A*02:01", "HLA-B*07:02", "HLA-A*01:01", "HLA-C*07:02", "HLA-B*57:01", "HLA-A*24:02", "HLA-B*27:05"]
REAL_PEPTIDES = PEPTIDES + ["LLFGYPVYV", "YLQPRTFLL", "GLCTLVAML", "ELAGIGILTV", "KRWIILGLNK", "RAKFKQLL", "AAAAAAAAAAA", "SIINF"]
REAL_BAD = ["SIIN", "ACDEFGHIKLMNPQRS", "SIINFEKLX", "siinfekl", "SIINFEKL*"]


def extract(archive, work, expect):
    got = sha256_file(archive)
    if got != expect:
        sys.exit("sha256 mismatch for %s: %s != %s" % (archive, got, expect))
    with tarfile.open(archive, "r:bz2") as t:
        t.extractall(work, filter="data")
    return got


def cmd_real(a):
    import pandas
    from mhcflurry import Class1AffinityPredictor
    csv.field_size_limit(10 ** 9)
    os.makedirs(a.work, exist_ok=True)
    sha = extract(a.archive, a.work, ARCHIVE_SHA256)
    mdir = os.path.join(a.work, "models.combined")
    manifest = list(csv.DictReader(open(os.path.join(mdir, "manifest.csv"))))
    nets, model_rows = [], []
    for r in manifest:
        h = json.loads(r["config_json"])["hyperparameters"]
        z = np.load(os.path.join(mdir, "weights_%s.npz" % r["model_name"]), allow_pickle=False)
        arrs = [z["array_%d" % i] for i in range(len(z.files))]
        assert arrs[0].shape == (0, 777), arrs[0].shape
        w = arrs[1:]
        layers = list(zip(w[0::2], w[1::2]))
        nets.append((h["topology"] == "with-skip-connections", layers))
        model_rows.append({"kind": "real_model", "model_name": r["model_name"], "topology": h["topology"],
                           "layer_sizes": h["layer_sizes"], "npz_shapes": [list(x.shape) for x in arrs],
                           "weights_sha256": sha256_file(os.path.join(mdir, "weights_%s.npz" % r["model_name"]))})
    sink = HashingSink()
    write_pack(sink, nets)
    if a.pack_out:
        with open(a.pack_out, "wb") as f:
            write_pack(f, nets)
    pred = Class1AffinityPredictor.load(mdir)
    rows = [{"kind": "meta", "oracle": "mhc_weights_oracle.py real", "versions": versions(), "archive": os.path.basename(a.archive),
             "archive_sha256": sha, "requires_external_data": True, "model_count": len(manifest),
             "model_names": [r["model_name"] for r in manifest], "pack_bytes": sink.n, "pack_sha256": sink.h.hexdigest(),
             "info_txt": open(os.path.join(mdir, "info.txt")).read()}] + model_rows
    seqs = {r["allele"]: r["sequence"] for r in csv.DictReader(open(os.path.join(mdir, "allele_sequences.csv")))}
    b62 = blosum62()
    for al in REAL_ALLELES:
        df = pred.predict_to_dataframe(REAL_PEPTIDES, allele=al, include_individual_model_predictions=True,
                                       include_percentile_ranks=True, throw=False)
        for i, p in enumerate(REAL_PEPTIDES):
            per = [float(df["model_pan_%d" % m].iloc[i]) for m in range(len(nets))]
            # independent numpy value (float64) for the same input
            x = np.concatenate([encode_peptide(b62, p), encode_allele(b62, seqs[al])])
            np_per = [to_ic50(forward(l, s, x)[0]) for s, l in nets]
            rows.append({"kind": "affinity", "allele": al, "peptide": p, "ic50": float(df["prediction"].iloc[i]),
                         "percentile": num(float(df["prediction_percentile"].iloc[i])), "per_model": per,
                         "per_model_numpy_float64": np_per,
                         "ic50_numpy_geomean": math.exp(sum(math.log(v) for v in np_per) / len(np_per))})
    for p in REAL_BAD:
        df = pred.predict_to_dataframe([p], allele="HLA-A*02:01", include_percentile_ranks=True, throw=False)
        rows.append({"kind": "affinity_invalid", "allele": "HLA-A*02:01", "peptide": p,
                     "ic50": num(float(df["prediction"].iloc[0])), "percentile": num(float(df["prediction_percentile"].iloc[0]))})
    # percent-rank table facts + transform on plain numpy from the CSV (independent of mhcflurry)
    pr = pandas.read_csv(os.path.join(mdir, "percent_ranks.csv"), index_col=0)
    edges = pr.index.values[1:-1].astype(float)
    rows.append({"kind": "percent_table", "alleles": int(pr.shape[1]), "rows": int(pr.shape[0]), "edges": int(len(edges)),
                 "edge_first": float(edges[0]), "edge_last": float(edges[-1])})
    probes = [float("nan"), 0.5, 1.0, 2.5, 16.570968, 19.955123, 33.406513, 332.123124, 11927.16048, 49461.39154905531, 50000.0, 60000.0]
    for al in ("HLA-A*02:01", "HLA-B*07:02"):
        cdf = pr[al].values.astype(float)
        res = percent_transform(edges, cdf, probes)
        rows.append({"kind": "percent_rank", "allele": al, "probes": [{"x": num(x), "pct": num(float(r))} for x, r in zip(probes, res)],
                     "cdf_at": {str(i): float(cdf[i]) for i in (0, 1, 2, 500, 999, 1000, 1001)}})
    # equal-pseudosequence fallback in the reference: alleles lacking a transform
    missing = [al for al in REAL_ALLELES if al not in pr.columns]
    cands = [al for al in seqs if al.startswith("HLA-") and al not in pr.columns
             and any(seqs[o] == seqs[al] for o in pr.columns if o in seqs and o != al)]
    cands = [al for al in cands if al in missing] + [al for al in cands if al not in missing][:3]
    for al in cands:
        donor = next(o for o in pr.columns if o in seqs and seqs[o] == seqs[al])
        df = pred.predict_to_dataframe(["SIINFEKL"], allele=al, include_percentile_ranks=True, throw=False)
        dd = pred.predict_to_dataframe(["SIINFEKL"], allele=donor, include_percentile_ranks=True, throw=False)
        rows.append({"kind": "percent_fallback", "allele": al, "donor": donor, "peptide": "SIINFEKL",
                     "percentile": num(float(df["prediction_percentile"].iloc[0])),
                     "donor_percentile": num(float(dd["prediction_percentile"].iloc[0]))})
    rows.append({"kind": "alleles_missing_from_percent_table", "alleles": missing})
    # allele table facts
    rows.append({"kind": "allele_table", "rows": len(seqs), "hla_rows": sum(1 for k in seqs if k.startswith("HLA-")),
                 "A0201": seqs["HLA-A*02:01"], "B0702": seqs["HLA-B*07:02"], "lengths": sorted({len(v) for v in seqs.values()})})
    # presentation (optional)
    if a.presentation_archive:
        from mhcflurry import Class1PresentationPredictor
        pw = os.path.join(a.work, "presentation")
        os.makedirs(pw, exist_ok=True)
        extract(a.presentation_archive, pw, PRES_ARCHIVE_SHA256)
        pp = Class1PresentationPredictor.load(os.path.join(pw, "models"))
        w = pp.weights_dataframe
        rows.append({"kind": "presentation_weights", "without_flanks": {k: float(w.loc["without_flanks", k]) for k in w.columns},
                     "with_flanks": {k: float(w.loc["with_flanks", k]) for k in w.columns}})
        df = pp.predict(REAL_PEPTIDES[:5], alleles=["HLA-A*02:01"])
        for _, r in df.iterrows():
            aff, proc = float(r["affinity"]), float(r["processing_score"])
            fi = min(max(1 - math.log(max(aff, 1e-12)) / math.log(50000), 0.0), 1.0)
            z = w.loc["without_flanks", "intercept"] + w.loc["without_flanks", "affinity_score"] * fi + w.loc["without_flanks", "processing_score"] * proc
            rows.append({"kind": "presentation", "allele": "HLA-A*02:01", "peptide": r["peptide"], "affinity": aff,
                         "processing_score": proc, "presentation_score": float(r["presentation_score"]),
                         "presentation_percentile": num(float(r["presentation_percentile"])),
                         "presentation_score_numpy": 1.0 / (1.0 + math.exp(-float(z)))})
    write_rows(os.path.join(a.out, "mhc_weights_real_oracle.jsonl.gz"), rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for n in ("synthetic", "names", "real"):
        p = sub.add_parser(n)
        p.add_argument("--out", required=True)
        if n == "real":
            p.add_argument("--archive", required=True)
            p.add_argument("--work", required=True)
            p.add_argument("--presentation-archive")
            p.add_argument("--pack-out")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    {"synthetic": cmd_synthetic, "names": cmd_names, "real": cmd_real}[a.cmd](a)


if __name__ == "__main__":
    main()
