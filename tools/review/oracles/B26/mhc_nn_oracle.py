#!/usr/bin/env python3
"""
MHC-NN-001 oracle (B26 review): an INDEPENDENT numpy implementation of the MHCflurry 2.0 class I pan-allele
binding-affinity network (models_class1_pan, release 20200610), written from the MHCflurry source
(openvax/mhcflurry 2.0.6 `amino_acid.py`, `encodable_sequences.py`, `regression_target.py`,
`ensemble_centrality.py`, `class1_neural_network.py::make_network`, `class1_affinity_predictor.py::predict_to_dataframe`)
and from the Keras graph stored in the release's manifest.csv (`network_json`).  It never reads the C# port.

Dependencies: python3 stdlib + numpy only (mhcflurry itself is OPTIONAL and used only by --mhcflurry).
Deterministic; prints the numbers the C# tests lock.

Sub-commands
------------
  blosum                       cell-by-cell BLOSUM62 comparison (mhcflurry source text vs ProteinAligner.cs and,
                               if still present, a private literal table in MhcflurryAffinityPredictor.cs);
                               prints the 21x21 table in C# literal form.
  layout                       left_pad_centered_right_pad index layouts for lengths 5..15 (X padding shown).
  transform                    to_ic50 / from_ic50 anchors.
  graph  --models DIR          reads the Keras graph + hyperparameters of every ensemble member from manifest.csv
                               (activation / dropout / skip wiring / merge method).
  predict --models DIR [--json OUT] [--mhcflurry]
                               per-network float64 forward pass for the case list + geometric-mean ensemble;
                               with --mhcflurry also runs the real Class1AffinityPredictor and prints the relative
                               differences.
  table  --models DIR          sha256 of the canonical (allele,sequence) listing + statistics of allele_sequences.csv.
  pack   --models DIR --out F  writes the 10 networks as an MHCF v1 weight pack (the format of LoadWeightPack).
  fixtures                     independent numpy read of the repo's embedded test fixtures (single net, skip net):
                               per-case IC50 / raw outputs, ensemble [single, skip] geometric vs arithmetic mean.
"""
import argparse
import csv
import hashlib
import json
import math
import os
import re
import struct
import subprocess
import sys

import numpy as np

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", ".."))
CS_PREDICTOR = os.path.join(REPO, "src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/MhcflurryAffinityPredictor.cs")
CS_PROTEIN_ALIGNER = os.path.join(REPO, "src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/ProteinAligner.cs")
TEST_DATA = os.path.join(REPO, "tests/Seqeron/Seqeron.Genomics.Tests/TestData/Mhcflurry")

# ---------------------------------------------------------------------------------------------------------
# amino_acid.py (mhcflurry 2.0.6), verbatim BLOSUM62 text (rows/columns A R N D C Q E G H I L K M F P S T W Y V X)
# ---------------------------------------------------------------------------------------------------------
BLOSUM62_TEXT = """
   A  R  N  D  C  Q  E  G  H  I  L  K  M  F  P  S  T  W  Y  V  X
A  4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0  0
R -1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3  0
N -2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3  0
D -2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3  0
C  0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1  0
Q -1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2  0
E -1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2  0
G  0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3  0
H -2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3  0
I -1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3  0
L -1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1  0
K -1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2  0
M -1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1  0
F -2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1  0
P -1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2  0
S  1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2  0
T  0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0  0
W -3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3  0
Y -2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1  0
V  0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4  0
X  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  1
"""

# COMMON_AMINO_ACIDS sorted by one-letter code, then "X" appended  =>  the AMINO_ACIDS order used for indexing.
AA = "".join(sorted("ARNDCQEGHILKMFPSTWYV")) + "X"
assert AA == "ACDEFGHIKLMNPQRSTVWYX"
AA_INDEX = {c: i for i, c in enumerate(AA)}
AA_INDEX.update({c.lower(): i for c, i in list(AA_INDEX.items())})   # amino_acid.py: lower-case supported
MAX_IC50 = 50000.0
MAX_LENGTH = 15            # peptide_encoding.max_length of every models_class1_pan member
PSEUDO_LEN = 37
STANDARD = "ACDEFGHIKLMNPQRSTVWY"   # class1_affinity_predictor regex ^[ACDEFGHIKLMNPQRSTVWY]+$ (after .upper())


def parse_blosum_text():
    lines = [l for l in BLOSUM62_TEXT.strip("\n").split("\n")]
    cols = lines[0].split()
    rows = {}
    for l in lines[1:]:
        parts = l.split()
        rows[parts[0]] = [int(v) for v in parts[1:]]
    # .loc[AMINO_ACIDS, AMINO_ACIDS]
    m = np.array([[rows[r][cols.index(c)] for c in AA] for r in AA], dtype=np.int64)
    assert (m == m.T).all()
    return m


BLOSUM = parse_blosum_text()


# ---------------------------------------------------------------------------------------------------------
# encodable_sequences.py::left_pad_centered_right_pad  (index layout) and amino_acid.fixed_vectors_encoding
# ---------------------------------------------------------------------------------------------------------
def peptide_index_layout(peptide, max_length=MAX_LENGTH):
    length = len(peptide)
    if length < 5 or length > max_length:
        raise ValueError("unsupported length %d" % length)
    result = np.full(max_length * 3, AA_INDEX["X"], dtype=np.int64)
    seq = np.array([AA_INDEX[c] for c in peptide], dtype=np.int64)
    result[:length] = seq                      # left aligned
    result[-length:] = seq                     # right aligned
    center_left_padding = int(math.floor((max_length - length) / 2))
    center_left_offset = max_length + center_left_padding
    result[center_left_offset:center_left_offset + length] = seq
    return result


def layout_string(peptide):
    idx = peptide_index_layout(peptide)
    return "".join(AA[i] for i in idx)


def encode_peptide(peptide):
    return BLOSUM[peptide_index_layout(peptide)].astype(np.float64).reshape(-1)    # (45*21,) = 945


def encode_allele(pseudosequence):
    idx = np.array([AA_INDEX[c] for c in pseudosequence], dtype=np.int64)
    return BLOSUM[idx].astype(np.float64).reshape(-1)                              # (37*21,) = 777


# ---------------------------------------------------------------------------------------------------------
# regression_target.py
# ---------------------------------------------------------------------------------------------------------
def to_ic50(x, max_ic50=MAX_IC50):
    return max_ic50 ** (1.0 - np.asarray(x, dtype=np.float64))


def from_ic50(ic50, max_ic50=MAX_IC50):
    x = 1.0 - np.log(np.maximum(ic50, 1e-12)) / np.log(max_ic50)
    return np.minimum(1.0, np.maximum(0.0, x))


def sigmoid(z):
    return 1.0 / (1.0 + np.exp(-z))


# ---------------------------------------------------------------------------------------------------------
# Network: weights from weights_<model>.npz (array_0 = cleared (0,777) allele embedding, then kernel,bias per Dense)
# ---------------------------------------------------------------------------------------------------------
class Net:
    def __init__(self, name, topology, kernels, biases):
        self.name, self.topology, self.kernels, self.biases = name, topology, kernels, biases

    def raw(self, x):
        """make_network wiring.  Dropout is the identity at inference (Keras)."""
        hidden = len(self.kernels) - 1
        densenet_layers = None if self.topology == "feedforward" else []
        cur = x
        for i in range(hidden):
            if densenet_layers is not None:
                densenet_layers.append(cur)
                cur = np.concatenate(densenet_layers[-2:]) if len(densenet_layers) > 1 else densenet_layers[0]
            cur = np.tanh(cur @ self.kernels[i] + self.biases[i])
        return float(sigmoid(cur @ self.kernels[hidden] + self.biases[hidden])[0])

    def ic50(self, peptide, pseudosequence):
        x = np.concatenate([encode_peptide(peptide), encode_allele(pseudosequence)])
        return float(to_ic50(self.raw(x)))


def load_models(models_dir):
    manifest = list(csv.DictReader(open(os.path.join(models_dir, "manifest.csv"))))
    nets = []
    for r in manifest:
        h = json.loads(r["config_json"])["hyperparameters"]
        assert h["activation"] == "tanh" and h["output_activation"] == "sigmoid"
        assert not h["batch_normalization"] and not h["locally_connected_layers"]
        assert not h["peptide_dense_layer_sizes"] and not h["allele_dense_layer_sizes"]
        assert h["peptide_allele_merge_method"] == "concatenate" and h["num_outputs"] == 1
        assert h["peptide_encoding"] == {"alignment_method": "left_pad_centered_right_pad", "max_length": 15,
                                         "vector_encoding_name": "BLOSUM62"}
        w = np.load(os.path.join(models_dir, "weights_%s.npz" % r["model_name"]))
        arrays = [w["array_%d" % i] for i in range(len(w.files))]
        assert arrays[0].shape == (0, 777), arrays[0].shape      # empty allele embedding: supplied at predict time
        arrays = arrays[1:]
        kernels = [a.astype(np.float64) for a in arrays[0::2]]
        biases = [a.astype(np.float64) for a in arrays[1::2]]
        assert len(kernels) == len(h["layer_sizes"]) + 1
        nets.append(Net(r["model_name"], h["topology"], kernels, biases))
    return nets


def load_allele_table(path):
    table = {}
    for line in open(path):
        line = line.rstrip("\n")
        if not line or line.startswith("#") or "," not in line:
            continue
        k, v = line.split(",", 1)
        if k == "allele":
            continue
        table[k] = v.strip()
    return table


# ---------------------------------------------------------------------------------------------------------
# The case list (>= 30 peptide x allele pairs, lengths 5..15, 12 alleles)
# ---------------------------------------------------------------------------------------------------------
CASES = [
    # (peptide, allele)
    ("SIINFEKL", "HLA-A*02:01"), ("GILGFVFTL", "HLA-A*02:01"), ("NLVPMVATV", "HLA-A*02:01"),
    ("ELAGIGILTV", "HLA-A*02:01"), ("AAAWYLWEV", "HLA-A*02:01"), ("SIINFEKL", "HLA-B*07:02"),
    ("SLYNTVATL", "HLA-A*02:01"), ("CINGVCWTV", "HLA-A*02:01"),
    ("GILGFVFTLAAA", "HLA-A*02:01"), ("GILGFVFTLAAAA", "HLA-A*02:01"), ("GILGFVFTLAAAAA", "HLA-A*02:01"),
    # lengths 5..15 on one allele (every centring parity, both ends of the supported window)
    ("GILGF", "HLA-A*02:01"), ("GILGFV", "HLA-A*02:01"), ("GILGFVF", "HLA-A*02:01"),
    ("GILGFVFTLT", "HLA-A*02:01"), ("GILGFVFTLTV", "HLA-A*02:01"), ("GILGFVFTLTVP", "HLA-A*02:01"),
    ("GILGFVFTLTVPS", "HLA-A*02:01"), ("GILGFVFTLTVPSE", "HLA-A*02:01"), ("GILGFVFTLTVPSER", "HLA-A*02:01"),
    # other alleles, known class I epitopes (8..11-mers)
    ("RAKFKQLL", "HLA-B*08:01"), ("FLRGRAYGL", "HLA-B*08:01"), ("CTELKLSDY", "HLA-A*01:01"),
    ("VTEHDTLLY", "HLA-A*01:01"), ("RLRAEAQVK", "HLA-A*03:01"), ("IVTDFSVIK", "HLA-A*11:01"),
    ("AVFDRKSDAK", "HLA-A*11:01"), ("TPRVTGGGAM", "HLA-B*07:02"), ("RPHERNGFTVL", "HLA-B*07:02"),
    ("RPPIFIRRL", "HLA-B*07:02"), ("HPVGEADYFEY", "HLA-B*35:01"), ("EPLPQGQLTAY", "HLA-B*35:01"),
    ("KRWIILGLNK", "HLA-B*27:05"), ("TSTLQEQIGW", "HLA-B*57:01"), ("KAFSPEVIPMF", "HLA-B*57:01"),
    ("QASQEVKNW", "HLA-B*57:01"), ("YLQPRTFLL", "HLA-A*24:02"), ("KTWGQYWQV", "HLA-A*02:01"),
    ("GLCTLVAML", "HLA-A*02:01"), ("SLLMWITQC", "HLA-A*02:01"), ("KLVALGINAV", "HLA-A*02:01"),
    ("ACDEFGHIKLMNPQR", "HLA-C*07:02"), ("STVWYACDEFGHIK", "HLA-C*04:01"), ("MNPQRSTVWYACD", "HLA-C*06:02"),
    ("HIKLMNPQRSTV", "HLA-A*68:02"), ("WYACDEFGH", "HLA-B*58:01"), ("LMNPQRSTV", "HLA-B*44:02"),
    ("EFGHIKLM", "HLA-B*15:01"), ("YFYFYFYFY", "HLA-B*40:01"),
]
SINGLE_NET = "PAN-CLASS1-1-3ed9fb2d2dcc9803"      # the embedded CI fixture member (feedforward [512,512])


def run_cases(nets, table):
    rows = []
    for pep, allele in CASES:
        ps = table[allele]
        per = [n.ic50(pep, ps) for n in nets]
        rows.append({
            "peptide": pep, "allele": allele, "length": len(pep), "per_network": per,
            "geomean": math.exp(sum(math.log(v) for v in per) / len(per)),
            "arith_mean": sum(per) / len(per),
            "single": next(v for n, v in zip(nets, per) if n.name == SINGLE_NET),
        })
    return rows


# ---------------------------------------------------------------------------------------------------------
# MHCF v1 pack reader / writer (format documented in MhcflurryAffinityPredictor.LoadWeightPack)
# ---------------------------------------------------------------------------------------------------------
def write_pack(nets, path):
    with open(path, "wb") as f:
        f.write(b"MHCF")
        f.write(struct.pack("<ii", 1, len(nets)))
        for n in nets:
            f.write(struct.pack("<ii", 0 if n.topology == "feedforward" else 1, len(n.kernels)))
            for k, b in zip(n.kernels, n.biases):
                f.write(struct.pack("<ii", k.shape[0], k.shape[1]))
                f.write(np.ascontiguousarray(k, dtype="<f4").tobytes())     # row-major (in, out)
                f.write(np.ascontiguousarray(b, dtype="<f4").tobytes())


def read_pack(path):
    data = open(path, "rb").read()
    assert data[:4] == b"MHCF"
    version, count = struct.unpack_from("<ii", data, 4)
    assert version == 1
    pos = 12
    nets = []
    for i in range(count):
        topo, layers = struct.unpack_from("<ii", data, pos)
        pos += 8
        ks, bs = [], []
        for _ in range(layers):
            din, dout = struct.unpack_from("<ii", data, pos)
            pos += 8
            k = np.frombuffer(data, dtype="<f4", count=din * dout, offset=pos).reshape(din, dout).astype(np.float64)
            pos += 4 * din * dout
            b = np.frombuffer(data, dtype="<f4", count=dout, offset=pos).astype(np.float64)
            pos += 4 * dout
            ks.append(k)
            bs.append(b)
        nets.append(Net("pack_%d" % i, "feedforward" if topo == 0 else "with-skip-connections", ks, bs))
    assert pos == len(data), "trailing bytes"
    return nets


# ---------------------------------------------------------------------------------------------------------
# sub-commands
# ---------------------------------------------------------------------------------------------------------
def cmd_blosum(_):
    print("# mhcflurry amino_acid.py BLOSUM62_MATRIX re-indexed to", AA)
    for i, c in enumerate(AA):
        print("    /* %s */ [%s]," % (c, ",".join("%2d" % v for v in BLOSUM[i])))
    # --- ProteinAligner.cs
    src = open(CS_PROTEIN_ALIGNER).read()
    labels = re.search(r'Labels\s*=\s*"([^"]+)"', src).group(1)
    body = src[src.index("sbyte[,] Blosum62"):]
    body = body[:body.index("};")]
    rows = [[int(v) for v in re.findall(r"-?\d+", l)] for l in re.findall(r"\{([^{}]+)\}", body)]
    assert len(rows) == len(labels) == len(rows[0]), (len(rows), len(labels))
    diff = 0
    for a in STANDARD:
        for b in STANDARD:
            v = rows[labels.index(a)][labels.index(b)]
            if v != BLOSUM[AA_INDEX[a], AA_INDEX[b]]:
                diff += 1
                print("DIFF ProteinAligner", a, b, v, BLOSUM[AA_INDEX[a], AA_INDEX[b]])
    print("ProteinAligner.cs labels %s : 20x20 standard block cells compared = 400, differing = %d" % (labels, diff))
    xrow = [rows[labels.index("X")][labels.index(c)] for c in STANDARD + "X"]
    print("ProteinAligner X row over %s = %s  (mhcflurry X row = 0 ... 0, X-X = 1: DIFFERENT, so X stays mhcflurry specific)"
          % (STANDARD + "X", xrow))
    # --- private literal in the C# predictor, if still present
    cs = open(CS_PREDICTOR).read()
    lit = re.findall(r"/\* ([A-Z]) \*/ \[([^\]]+)\]", cs)
    if lit:
        order = "".join(c for c, _ in lit)
        print("MhcflurryAffinityPredictor.cs private literal rows (order %s)" % order)
        d2 = 0
        for c, vals in lit:
            vals = [int(v) for v in vals.split(",")]
            for j, v in enumerate(vals):
                if v != BLOSUM[AA_INDEX[c], j]:
                    d2 += 1
        print("  cells compared = 441, differing = %d" % d2)
    else:
        print("MhcflurryAffinityPredictor.cs: no private BLOSUM62 literal (derived from ProteinAligner.Score)")


def cmd_layout(_):
    probe = "ACDEFGHIKLMNPQR"
    for n in range(5, 16):
        pep = probe[:n]
        s = layout_string(pep)
        print("len %2d  %s | %s | %s   (center_left_padding=%d)" % (n, s[:15], s[15:30], s[30:], (15 - n) // 2))


def cmd_transform(_):
    for x in (0.0, 0.25, 0.5, 0.75, 1.0):
        print("to_ic50(%.2f) = %.12f" % (x, to_ic50(x)))
    for v in (0.5, 1.0, 5.0, 50.0, 500.0, 5000.0, 50000.0, 1e6):
        print("from_ic50(%g) = %.15f" % (v, from_ic50(v)))
    # logit of the output that gives exactly the classification cutoffs
    for t in (50.0, 500.0):
        p = 1 - math.log(t) / math.log(MAX_IC50)
        print("cutoff %g nM  <->  sigmoid output %.15f  (output bias logit %.15f)" % (t, p, math.log(p / (1 - p))))


def cmd_graph(a):
    for r in csv.DictReader(open(os.path.join(a.models, "manifest.csv"))):
        c = json.loads(r["config_json"])
        h = c["hyperparameters"]
        nj = json.loads(c["network_json"])
        print("==", r["model_name"], h["topology"], h["layer_sizes"], "activation", h["activation"], "output",
              h["output_activation"], "dropout_probability", h["dropout_probability"], "batch_norm",
              h["batch_normalization"], "merge", h["peptide_allele_merge_method"],
              "keras", nj["keras_version"], nj["backend"])
        if h["topology"] != "feedforward" or r["model_name"].endswith("3ed9fb2d2dcc9803"):
            for l in nj["config"]["layers"]:
                cfg = l["config"]
                ib = [x[0] for x in l["inbound_nodes"][0]] if l["inbound_nodes"] else []
                print("   %-12s %-24s act=%s units=%s rate=%s <- %s" % (
                    l["class_name"], l["name"], cfg.get("activation"), cfg.get("units"), cfg.get("rate"), ib))


def cmd_predict(a):
    nets = load_models(a.models)
    table = load_allele_table(os.path.join(a.models, "allele_sequences.csv"))
    rows = run_cases(nets, table)
    print("%d cases, %d networks (order: %s)" % (len(rows), len(nets), ", ".join(n.name[-8:] for n in nets)))
    ref = None
    if a.mhcflurry:
        import warnings
        warnings.filterwarnings("ignore")
        from mhcflurry import Class1AffinityPredictor
        ref = Class1AffinityPredictor.load(a.models)
    worst_ens = worst_net = 0.0
    for r in rows:
        line = "%-16s %-12s len=%2d ens(geo)=%16.9f arith=%16.9f single(3ed9fb2d)=%16.9f" % (
            r["peptide"], r["allele"], r["length"], r["geomean"], r["arith_mean"], r["single"])
        if ref is not None:
            df = ref.predict_to_dataframe([r["peptide"]], allele=r["allele"], include_individual_model_predictions=True,
                                          include_percentile_ranks=False, include_confidence_intervals=False)
            rr = float(df.prediction.iloc[0])
            per = [float(df["model_pan_%d" % i].iloc[0]) for i in range(len(nets))]
            r["mhcflurry_ensemble"] = rr
            r["mhcflurry_per_network"] = per
            e = abs(r["geomean"] - rr) / rr
            en = max(abs(x - y) / y for x, y in zip(r["per_network"], per))
            worst_ens, worst_net = max(worst_ens, e), max(worst_net, en)
            line += "  | mhcflurry ens=%16.9f relErr=%.1e  per-net max relErr=%.1e" % (rr, e, en)
        print(line)
    if ref is not None:
        print("worst relative difference numpy-float64 vs real mhcflurry (float32 torch): ensemble %.2e, per network %.2e"
              % (worst_ens, worst_net))
    if a.json:
        with open(a.json, "w") as f:
            json.dump(rows, f, indent=1)


def cmd_table(a):
    t = load_allele_table(os.path.join(a.models, "allele_sequences.csv"))
    canon = "".join("%s,%s\n" % (k, t[k]) for k in sorted(t))
    print("rows", len(t), "HLA-", sum(1 for k in t if k.startswith("HLA-")),
          "lengths", sorted(set(len(v) for v in t.values())),
          "alphabet", "".join(sorted(set("".join(t.values())))))
    print("sha256(sorted 'allele,sequence\\n' listing) =", hashlib.sha256(canon.encode()).hexdigest())
    for k in ("HLA-A*02:01", "HLA-B*07:02", "HLA-A*01:01", "HLA-C*07:02", "H-2-Kb", "H-2-Kq"):
        print("  ", k, t[k])
    sha_file = hashlib.sha256(open(os.path.join(a.models, "allele_sequences.csv"), "rb").read()).hexdigest()
    print("sha256(allele_sequences.csv bytes) =", sha_file)


def cmd_pack(a):
    nets = load_models(a.models)
    write_pack(nets, a.out)
    print("wrote", a.out, os.path.getsize(a.out), "bytes,", len(nets), "networks; sha256",
          hashlib.sha256(open(a.out, "rb").read()).hexdigest())


def cmd_fixtures(_):
    table_path = os.path.join(REPO, "src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/Resources/mhcflurry.allele_sequences.csv")
    table = load_allele_table(table_path)
    single = read_pack(os.path.join(TEST_DATA, "mhcflurry_single_net.bin"))[0]
    skip = read_pack(os.path.join(TEST_DATA, "mhcflurry_skip_net.bin"))[0]
    print("single:", single.topology, [k.shape for k in single.kernels])
    print("skip  :", skip.topology, [k.shape for k in skip.kernels])
    print("# single-net (PAN-CLASS1-1-3ed9fb2d2dcc9803) float64 IC50 over the bundled table")
    for pep, allele in CASES:
        print('    [TestCase("%s", "%s", %.12g)]' % (pep, allele, single.ic50(pep, table[allele])))
    ps = table["HLA-A*02:01"]
    x = np.concatenate([encode_peptide("SIINFEKL"), encode_allele(ps)])
    print("skip net SIINFEKL/A*02:01 raw = %.15f ic50 = %.10f" % (skip.raw(x), skip.ic50("SIINFEKL", ps)))
    print("# ensemble [single, skip]  geometric mean (exp(mean(log))) vs arithmetic mean vs mean-of-outputs")
    for pep, allele in (("SIINFEKL", "HLA-A*02:01"), ("GILGFVFTL", "HLA-A*02:01"), ("NLVPMVATV", "HLA-A*02:01"),
                        ("SIINFEKL", "HLA-B*07:02")):
        ps = table[allele]
        a, b = single.ic50(pep, ps), skip.ic50(pep, ps)
        xx = np.concatenate([encode_peptide(pep), encode_allele(ps)])
        oa, ob = single.raw(xx), skip.raw(xx)
        print("  %-10s %-12s single=%.9f skip=%.9f geomean=%.9f arith=%.9f ic50(mean output)=%.9f" % (
            pep, allele, a, b, math.sqrt(a * b), (a + b) / 2, float(to_ic50((oa + ob) / 2))))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("blosum").set_defaults(fn=cmd_blosum)
    sub.add_parser("layout").set_defaults(fn=cmd_layout)
    sub.add_parser("transform").set_defaults(fn=cmd_transform)
    sub.add_parser("fixtures").set_defaults(fn=cmd_fixtures)
    for name, fn in (("graph", cmd_graph), ("predict", cmd_predict), ("table", cmd_table), ("pack", cmd_pack)):
        p = sub.add_parser(name)
        p.add_argument("--models", required=True, help="models.combined directory of models_class1_pan.selected.20200610")
        if name == "predict":
            p.add_argument("--json")
            p.add_argument("--mhcflurry", action="store_true")
        if name == "pack":
            p.add_argument("--out", required=True)
        p.set_defaults(fn=fn)
    a = ap.parse_args()
    a.fn(a)


if __name__ == "__main__":
    main()
