#!/usr/bin/env python3
"""NEO-PROCESS-001 oracle, part 2: MHCflurry 2.0 antigen-processing predictor (Conv1D network), independent of the C# code.

Research-grade, alpha, not for clinical or diagnostic use.

What it computes: the output of the MHCflurry class-I antigen-processing network (O'Donnell, Rubinsteyn, Laserson 2020, Cell Syst 11:42-48.e7,
doi:10.1016/j.cels.2020.06.010) for (peptide, N-flank, C-flank), from
  * the ORIGINAL TOOL: mhcflurry 2.5.45 (PyPI, Apache-2.0, `Class1ProcessingNeuralNetwork` / `Class1ProcessingPredictor`, torch 2.16 CPU)
    loading the released 2020 weights `models_class1_presentation.20200611.tar.bz2` (sha256 6193efee...102e, github.com/openvax/mhcflurry
    releases pre-2.0; processing_predictor_with_flanks = 8 networks, processing_predictor_without_flanks = 8 networks; the weights are
    NOT committed: 135 MB archive, Apache-2.0), and
  * a plain-NumPy re-implementation of the forward pass transcribed from the tool's source (class1_processing_neural_network.py:
    Class1ProcessingModel.forward and helpers, flanking_encoding.py: FlankingEncoding._fixed_length_index_encoding, amino_acid.py BLOSUM62),
    which is checked here against the tool (assertion, max |diff| < 1e-5) before anything is written.
Row kinds written to the corpus:
  meta       - versions, archive sha256, hyperparameters of the real networks
  blosum     - the 21x21 BLOSUM62 matrix with the all-zero X row/column (order ACDEFGHIKLMNPQRSTVWYX) exactly as the tool encodes
  synthetic  - tiny random networks (Keras weight order, float32 values) with expected outputs from the tool AND the NumPy reference
               (these are the committed, self-contained C# test inputs)
  real       - per-network outputs and ensemble mean of the real 2020 networks for peptide/flank cases (HAND-OFF test: the C# test needs
               the caller to supply the unpacked archive; the expected values are committed, the weights are not)
  encoding   - index-encoding cases of the flank/peptide layout (left X pad of the N flank, truncation, right X pad)
  error      - inputs the tool rejects (peptide length 0 or > peptide_max_length)
Usage:  python3 -m venv v && v/bin/pip install mhcflurry==2.5.45 numpy && v/bin/python -I tools/review/oracles/B31/neo_process_mhcflurry_oracle.py
        (network: github.com release download of the 135 MB archive, user agent Seqeron-review/1.0; about 3 minutes)
Output: tests/Seqeron/Seqeron.Genomics.Tests/TestData/Mhcflurry/neo_process_mhcflurry_oracle.jsonl.gz
"""
import csv, glob, gzip, hashlib, io, json, math, sys, tarfile, tempfile, urllib.request
from pathlib import Path

import numpy as np
import mhcflurry
from mhcflurry import amino_acid as aa
from mhcflurry.class1_processing_neural_network import Class1ProcessingNeuralNetwork
from mhcflurry.class1_processing_predictor import Class1ProcessingPredictor

URL = "https://github.com/openvax/mhcflurry/releases/download/pre-2.0/models_class1_presentation.20200611.tar.bz2"
SHA = "6193efee43e768c605b1869b1a7da2b8b89a31140f49cf45449fae17b5b7102e"
OUT = Path(__file__).resolve().parents[4] / "tests/Seqeron/Seqeron.Genomics.Tests/TestData/Mhcflurry/neo_process_mhcflurry_oracle.jsonl.gz"
BL = aa.BLOSUM62_MATRIX.values.astype(np.float64)
IDX = aa.AMINO_ACID_INDEX


# ---------------------------------------------------------------- NumPy reference (transcribed from the tool's source) ----------
def encode(pep, nf, cf, pmax, nl, cl):
    """flanking_encoding.py: N flank right-aligned (left X pad / keep last nl), peptide, C flank (keep first cl), right X pad to nl+pmax+cl."""
    nfp = (nf[-nl:] if len(nf) >= nl else "X" * (nl - len(nf)) + nf) if nl > 0 else ""
    cfp = cf[:cl] if cl > 0 else ""
    row = nfp + pep + cfp
    row += "X" * (nl + pmax + cl - len(row))
    return row, np.array([BL[IDX.get(ch.upper(), IDX["X"])] for ch in row])


def conv_same(x, k, b):
    """Keras Conv1D(padding='same') with zero padding; kernel (K, Cin, Cout); odd K (the released networks use 13 and 17)."""
    K, L = k.shape[0], x.shape[0]
    lp = (K - 1) // 2
    xp = np.vstack([np.zeros((lp, x.shape[1])), x, np.zeros((K - 1 - lp, x.shape[1]))])
    out = sum(xp[j:j + L] @ k[j] for j in range(K))
    return out + b


def forward(W, hp, pep, nf, cf):
    nl, cl, pmax, avg = hp["n_flank_length"], hp["c_flank_length"], hp["peptide_max_length"], hp["flanking_averages"]
    act = (lambda v: np.maximum(v, 0.0)) if hp.get("convolutional_activation", "relu") == "relu" else np.tanh
    _, x = encode(pep, nf, cf, pmax, nl, cl)
    L, seq_len = len(pep), nl + pmax + cl
    conv = act(conv_same(x, W[0], W[1]))

    def post(i0, i1):
        return np.tanh(conv_same(act(conv_same(conv, W[i0], W[i0 + 1])), W[i1], W[i1 + 1]))[:, 0]

    n, c = post(2, 6), post(4, 8)  # Keras order: conv1, n_post_0, c_post_0, n_post_1, c_post_1, [n_avg, c_avg], output

    def maxpool(v, lo, hi):  # masked max of (v+1)*mask minus 1, sign flipped; empty mask gives -(-1) = 1
        sel = v[lo:hi]
        return -(max(sel) if len(sel) else -1.0)

    feats = [n[nl], maxpool(n, nl + 1, nl + L)]
    if avg and nl > 0:
        m = np.zeros(seq_len); m[0:nl] = 1
        feats.append(np.tanh((((conv + 1) * m[:, None]).sum(0) / seq_len - 1) @ W[10] + W[11])[0])
    feats += [c[nl + L - 1], maxpool(c, nl, nl + L - 1)]
    if avg and cl > 0:
        m = np.zeros(seq_len); m[nl + L: nl + L + cl] = 1
        i = 12 if nl > 0 and avg else 10
        feats.append(np.tanh((((conv + 1) * m[:, None]).sum(0) / seq_len - 1) @ W[i] + W[i + 1])[0])
    z = np.array(feats) @ W[-2][:, 0] + W[-1][0]
    return 1.0 / (1.0 + np.exp(-z))


# ---------------------------------------------------------------- synthetic tiny networks ------------------------------------------
def keras_shapes(nl, cl, F, k, d, avg):
    s = [(k, 21, F), (F,), (1, F, d), (d,), (1, F, d), (d,), (1, d, 1), (1,), (1, d, 1), (1,)]
    nf = 4
    if avg and nl > 0:
        s += [(F, 1), (1,)]; nf += 1
    if avg and cl > 0:
        s += [(F, 1), (1,)]; nf += 1
    return s + [(nf, 1), (1,)]


def build(nl, cl, F, k, d, avg, act, seed):
    hp = dict(convolutional_activation=act, n_flank_length=nl, c_flank_length=cl, convolutional_filters=F, convolutional_kernel_size=k,
              post_convolutional_dense_layer_sizes=[d], flanking_averages=avg, peptide_max_length=15, dropout_rate=0.0)
    nn = Class1ProcessingNeuralNetwork(**hp)
    nn.network_json = '{"hyperparameters":{}}'
    rng = np.random.RandomState(seed)
    W = [rng.normal(0, 0.5, size=s).astype(np.float32) for s in keras_shapes(nl, cl, F, k, d, avg)]
    nn.network().set_weights_list(W, auto_convert_keras=True)
    return nn, W, hp


CASES = [("SIINFEKL", "MKT", "LLA"), ("GILGFVFTL", "AAAAA", "GGSGG"), ("A", "K", "L"), ("NLVPMVATV", "", ""), ("KLVALGINAV", "QWERTYUIOP", "ASDFGHJKL"),
         ("AAAAAAAAAAAAAAA", "LLLLL", "KKKKK"), ("SLYNTVATL", "XX", "W"), ("siinfekl", "mkt", "lla"), ("YLQPRTFLL", "SSSS", ""),
         ("ELAGIGILTV", "", "GSGSGSGSGSGSGS"), ("PEPTIDEXX", "NXC", "XXX"), ("MM", "WWWWWWWW", "WW"), ("RAKFKQLL", "ABCDE", "FGHIK")]


def main():
    rows = [{"kind": "meta", "mhcflurry": mhcflurry.__version__, "numpy": np.__version__, "archive_url": URL, "archive_sha256": SHA}]
    rows.append({"kind": "blosum", "order": "".join(aa.AMINO_ACIDS), "matrix": BL.astype(int).tolist()})
    worst = 0.0
    # --- synthetic ---------------------------------------------------------------------------------------------------------
    for name, cfg in [("syn_relu_5_5", (5, 5, 6, 5, 3, True, "relu", 11)), ("syn_tanh_5_5", (5, 5, 4, 3, 2, True, "tanh", 12)),
                      ("syn_noflank", (0, 0, 4, 3, 3, False, "relu", 13)), ("syn_3_2", (3, 2, 5, 3, 4, True, "relu", 14)),
                      ("syn_n_only", (5, 0, 4, 5, 3, True, "relu", 15))]:
        nn, W, hp = build(*cfg)
        exp = []
        for pep, nf, cf in CASES:
            got = float(nn.predict(peptides=[pep], n_flanks=[nf], c_flanks=[cf])[0])
            ref = float(forward([w.astype(np.float64) for w in W], hp, pep, nf, cf))
            worst = max(worst, abs(got - ref))
            exp.append({"peptide": pep, "n_flank": nf, "c_flank": cf, "tool": got, "numpy": ref})
        rows.append({"kind": "synthetic", "name": name, "hyperparameters": {k: v for k, v in hp.items()}, "weights": [{"shape": list(w.shape), "data": [float(v) for v in w.ravel()]} for w in W], "cases": exp})
    assert worst < 1e-5, worst
    # --- real 2020 networks ----------------------------------------------------------------------------------------------------
    raw = urllib.request.urlopen(urllib.request.Request(URL, headers={"User-Agent": "Seqeron-review/1.0"}), timeout=600).read()
    assert hashlib.sha256(raw).hexdigest() == SHA
    tmp = tempfile.mkdtemp(prefix="mhcf_proc_")
    with tarfile.open(fileobj=io.BytesIO(raw), mode="r:bz2") as t:
        t.extractall(tmp, members=[m for m in t.getmembers() if "processing_predictor_with" in m.name and ("npz" in m.name or "manifest" in m.name)], filter="data")
    del raw
    worst_real = 0.0
    for variant in ("with_flanks", "without_flanks"):
        d = f"{tmp}/models/processing_predictor_{variant}"
        pred = Class1ProcessingPredictor.load(d)
        manifest = list(csv.DictReader(open(d + "/manifest.csv")))
        nl, cl = (5, 5) if variant == "with_flanks" else (0, 0)
        hps, Ws, files = [], [], []
        for r in manifest:  # per-network hyperparameters (the released ensemble is heterogeneous: kernel 11-17, 256/512 filters, relu/tanh, dense 8/16)
            h = json.loads(r["config_json"])["hyperparameters"]
            hps.append(dict(n_flank_length=nl, c_flank_length=cl, flanking_averages=h["flanking_averages"], peptide_max_length=15,
                            convolutional_activation=h["convolutional_activation"]))
            f = f"{d}/weights_{r['model_name']}.npz"
            files.append(f)
            z = np.load(f)
            Ws.append([z[f"array_{i}"].astype(np.float64) for i in range(len(z.files))])
        cases = []
        for pep, nf, cf in CASES:
            if variant == "without_flanks":
                kw = dict(peptides=[pep])
            else:
                kw = dict(peptides=[pep], n_flanks=[nf], c_flanks=[cf])
            per_tool = [float(m.predict(**kw)[0]) for m in pred.models]
            per_ref = [float(forward(W, hp, pep, nf if nl else "", cf if cl else "")) for W, hp in zip(Ws, hps)]
            ens = float(pred.predict(**kw)[0])
            worst_real = max(worst_real, max(abs(a - b) for a, b in zip(per_tool, per_ref)), abs(ens - float(np.mean(per_tool))))
            cases.append({"peptide": pep, "n_flank": nf if nl else "", "c_flank": cf if cl else "", "per_network_tool": per_tool, "per_network_numpy": per_ref, "ensemble_tool": ens, "ensemble_mean_of_networks": float(np.mean(per_tool))})
        rows.append({"kind": "real", "variant": variant, "network_files": [Path(f).name for f in files], "n_networks": len(files), "hyperparameters": [{"activation": h["convolutional_activation"], "kernel": Ws[i][0].shape[0], "filters": Ws[i][0].shape[2], "dense": Ws[i][2].shape[2]} for i, h in enumerate(hps)], "cases": cases})
    assert worst_real < 1e-5, worst_real
    # --- encoding + errors ---------------------------------------------------------------------------------------------------------
    for pep, nf, cf in CASES:
        row, _ = encode(pep, nf, cf, 15, 5, 5)
        rows.append({"kind": "encoding", "peptide": pep, "n_flank": nf, "c_flank": cf, "n_flank_length": 5, "c_flank_length": 5, "peptide_max_length": 15, "layout": row})
    for pep in ("", "A" * 16):
        try:
            pred.predict(peptides=[pep])
            rows.append({"kind": "error", "peptide": pep, "raised": False})
        except Exception as e:  # noqa: BLE001 - recording the tool's behaviour
            rows.append({"kind": "error", "peptide": pep, "raised": True, "type": type(e).__name__})
    rows[0]["max_abs_diff_numpy_vs_tool_synthetic"] = worst
    rows[0]["max_abs_diff_numpy_vs_tool_real"] = worst_real
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(OUT, "wt", encoding="utf-8", compresslevel=9) as f:
        for r in rows:
            f.write(json.dumps(r, separators=(",", ":")) + "\n")
    print(len(rows), "rows", OUT.stat().st_size, "bytes; worst synthetic", worst, "worst real", worst_real)


if __name__ == "__main__":
    main()
