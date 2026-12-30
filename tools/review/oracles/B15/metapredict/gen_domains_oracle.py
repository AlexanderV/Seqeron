#!/usr/bin/env python3
"""Oracle for DisorderPredictor.PredictDisorderDomains / PredictMetapredictDomains (audit R4-A7).

usage: gen_domains_oracle.py <metapredict-sdist-dir> <testdata-dir> [<compiled-cython-dir>]
       gen_domains_oracle.py <metapredict-sdist-dir> <testdata-dir> real     (parity print for the Evidence, nothing written)

Uses the UNMODIFIED metapredict 3.1.1 backend/domain_definition.py (get_domains: Savitzky-Golay smoothing, np.clip, and the
domain decomposition), both its pure-Python implementation (use_python=True, metapredict V2) and the Cython implementation
(default; compiled here from the sdist's backend/cython/domain_definition.pyx, directory given as 3rd argument; the script
asserts both give identical boundaries), and the unmodified architectures.py / encode_sequence.py for the network flow
(predict(): float32 forward, np.clip, np.round(., 4), then get_domains on the rounded float32 array).
Writes into <testdata-dir>:
  metapredict_synth_domains_scores_oracle.tsv   score-profile cases (parameter sets x profiles, incl. short / tiny inputs)
  metapredict_synth_domains_oracle.tsv          synthetic networks x protein sequences (the 5 FASTA records of the sdist data/test_data.fasta)
"""
import importlib.util, os, sys, warnings
import numpy as np, torch

sdist, out = sys.argv[1], sys.argv[2]
cy_dir = sys.argv[3] if len(sys.argv) > 3 and sys.argv[3] != "real" else None
real = len(sys.argv) > 3 and sys.argv[3] == "real"
import types
exc = load_exc = types.ModuleType("metapredict.metapredict_exceptions")   # domain_definition.py imports DomainError from the package, whose
exec(open(os.path.join(sdist, "metapredict/metapredict_exceptions.py")).read(), exc.__dict__)   # __init__ would pull in tqdm etc.:
sys.modules["metapredict"] = types.ModuleType("metapredict"); sys.modules["metapredict.metapredict_exceptions"] = exc   # load the real module file only
def load(name, rel):
    spec = importlib.util.spec_from_file_location(name, os.path.join(sdist, rel))
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m
dd = load("dd", "metapredict/backend/domain_definition.py")
arch = load("arch", "metapredict/backend/architectures.py")
enc = load("enc", "metapredict/backend/encode_sequence.py")
cy = None
if cy_dir:
    sys.path.insert(0, cy_dir)
    import domain_definition_cy as cy
    dd.CYTHON_build_domains_from_values = cy.build_domains_from_values
    dd._CYTHON_AVAILABLE = True
warnings.simplefilter("ignore")

def domains(seq, scores, **kw):
    py = dd.get_domains(seq, scores, use_python=True, **kw)
    if cy is not None:
        c = dd.get_domains(seq, scores, use_python=False, **kw)
        assert np.array_equal(py[0], c[0]) and [x[:2] for x in py[1]] == [x[:2] for x in c[1]] and [x[:2] for x in py[2]] == [x[:2] for x in c[2]], (kw, "python/cython differ")
    return py

def fmt(ds): return ";".join(f"{a}-{b}" for a, b, _ in ds) or "."
def fl(v): return ",".join(repr(float(x)) for x in v)

# ---------------------------------------------------------------- A. score profiles
rng = np.random.default_rng(20261230)
def profile(n, segs, noise):
    v = np.zeros(n); pos = 0; level = rng.random() < 0.5
    for L in segs:
        v[pos:pos + L] = (0.8 if level else 0.15); pos += L; level = not level
        if pos >= n: break
    v[pos:] = 0.8 if level else 0.15
    return np.clip(v + rng.normal(0, noise, n), 0, 1)

cases = []
for n, segs, noise in [(300, [60, 40, 90, 25, 50], 0.05), (300, [20, 15, 18, 14, 22, 30], 0.2), (500, [120, 8, 70, 30, 200], 0.1),
                       (120, [50, 30], 0.15), (80, [12, 9, 14, 11, 10], 0.25), (45, [10, 12, 8, 9], 0.3), (31, [15, 16], 0.1),
                       (30, [15, 15], 0.1), (24, [12, 12], 0.1), (25, [12, 13], 0.1), (11, [5, 6], 0.1), (3, [1, 2], 0.0),
                       (1, [1], 0.0), (2, [1, 1], 0.0), (700, [100, 35, 80, 21, 150, 49, 60], 0.12)]:
    cases.append(profile(n, segs, noise))
cases.append(np.full(40, 0.5)); cases.append(np.zeros(60)); cases.append(np.ones(60)); cases.append(np.full(60, 0.4199999)); cases.append(np.full(60, 0.4200001))   # NOT np.full(.., 0.42): a smoothed value within ~1e-16 of the threshold is a float tie (ulp-level scipy vs C# difference)
params = [dict(), dict(disorder_threshold=0.42), dict(disorder_threshold=0.65, minimum_IDR_size=20),
          dict(minimum_IDR_size=5, gap_closure=4, minimum_folded_domain=30),
          dict(minimum_folded_domain=80, override_folded_domain_minsize=True),
          dict(disorder_threshold=0.3, minimum_IDR_size=1, gap_closure=1, minimum_folded_domain=1),
          dict(minimum_IDR_size=40, gap_closure=0), dict(minimum_IDR_size=0)]
rows = []
for ci, sc in enumerate(cases):
    seq = "A" * len(sc)
    for pi, kw in enumerate(params):
        d = dict(disorder_threshold=0.5, minimum_IDR_size=12, minimum_folded_domain=50, gap_closure=10, override_folded_domain_minsize=False); d.update(kw)
        sm, idr, fd = domains(seq, sc, **d)
        rows.append((f"c{ci}p{pi}", len(sc), d["disorder_threshold"], d["minimum_IDR_size"], d["minimum_folded_domain"], d["gap_closure"],
                     int(d["override_folded_domain_minsize"]), fl(sc), fl(sm), fmt(idr), fmt(fd)))

# ---------------------------------------------------------------- B. networks
def fasta(path):
    recs, name, buf = [], None, []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if name: recs.append((name, "".join(buf)))
            name, buf = line[1:].split("|")[1], []
        elif line: buf.append(line)
    recs.append((name, "".join(buf))); return recs
seqs = fasta(os.path.join(sdist, "metapredict/data/test_data.fasta"))

def run(model, seq):
    x = enc.one_hot(seq).view(1, len(seq), -1)
    with torch.no_grad():
        return model(x.float()).numpy()[0, :, 0]

def flow(model, seq, thr):
    y = np.round(np.clip(run(model, seq), 0, 1), 4)             # predict(): float32 -> clip -> np.round(., 4)
    sm, idr, fd = dd.get_domains(seq, y, disorder_threshold=thr)  # get_domains defaults: 12 / 50 / 10
    return y, sm, idr, fd

def models_synth():
    n = os.path.join(out)
    m1 = arch.BRNN_MtM(20, 5, 1, 1, "cpu"); m1.load_state_dict(torch.load(os.path.join(n, "metapredict_synth_v1.pt"), weights_only=False, map_location="cpu"))
    m2 = arch.BRNN_MtM(20, 10, 2, 1, "cpu"); m2.load_state_dict(torch.load(os.path.join(n, "metapredict_synth_v2.pt"), weights_only=True, map_location="cpu"))
    m3 = arch.BRNN_MtM_lightning.from_checkpoint(os.path.join(n, "metapredict_synth_v3.ckpt"))
    return {"V1": (m1, 0.42), "V2": (m2, 0.5), "V3": (m3, 0.5)}

if real:
    n = os.path.join(sdist, "metapredict/backend/networks")
    m1 = arch.BRNN_MtM(20, 5, 1, 1, "cpu"); m1.load_state_dict(torch.load(os.path.join(n, "meta_predict_disorder_100e_v1.pt"), weights_only=False, map_location="cpu"))
    m2 = arch.BRNN_MtM(20, 10, 2, 1, "cpu"); m2.load_state_dict(torch.load(os.path.join(n, "metameta_2_7_22_nl2_hs20_b32_V3.pt"), weights_only=True, map_location="cpu"))
    m3 = arch.BRNN_MtM_lightning.from_checkpoint(os.path.join(n, "epoch099_val_loss1107.08.ckpt"), map_location="cpu")
    for ver, (m, thr) in {"V1": (m1, 0.42), "V2": (m2, 0.5), "V3": (m3, 0.5)}.items():
        for name, s in seqs:
            y, sm, idr, fd = flow(m.eval(), s, thr)
            print(f"{name}\t{ver}\t{len(s)}\tIDR {fmt(idr)}\tFD {fmt(fd)}")
    sys.exit()

hdr = ("# unmodified metapredict 3.1.1 domain_definition.get_domains (savgol_filter + np.clip + decomposition), torch %s, numpy %s, scipy-based; "
       "python and Cython implementations asserted identical\n" % (torch.__version__, np.__version__))
with open(os.path.join(out, "metapredict_synth_domains_scores_oracle.tsv"), "w") as f:
    f.write(hdr + "# name\tn\tthreshold\tminIDR\tminFolded\tgapClosure\toverride\tscores\tsmoothed\tIDR start-end (0-based, half-open)\tfolded\n")
    for r in rows: f.write("\t".join(map(str, r)) + "\n")

nets = models_synth()
with open(os.path.join(out, "metapredict_synth_domains_oracle.tsv"), "w") as f:
    f.write(hdr + "# protein\tversion\tthreshold\tsequence\trounded float32 scores (predict(): clip, np.round 4)\tIDR\tfolded\n")
    for ver, (m, thr) in nets.items():
        m.eval()
        for name, s in seqs:
            for t in (thr, 0.25):
                y, sm, idr, fd = flow(m, s, t)
                f.write(f"{name}\t{ver}\t{t}\t{s}\t" + ",".join(f"{v:.9g}" for v in y) + f"\t{fmt(idr)}\t{fmt(fd)}\n")
print("ok", len(rows), "score cases")
