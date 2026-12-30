#!/usr/bin/env python3
"""Oracle for DisorderPredictor.PredictPlddt (audit R4-A7).

usage: gen_plddt_oracle.py <metapredict-sdist-dir> <testdata-dir>          write synthetic networks + oracle
       gen_plddt_oracle.py <metapredict-sdist-dir> <testdata-dir> real     print the same table for the real pLDDT networks (parity record)

Runs the UNMODIFIED metapredict 3.1.1 backend/predictor.py `predict_pLDDT` end to end (single-sequence path: one-hot -> network ->
x multiplier -> optional disorder-score conversion -> np.clip -> np.round(., 4)); only `get_model` is replaced to hand it SYNTHETIC
seeded networks of the real pLDDT architectures (no third-party weights are redistributed):
  V1  BRNN_MtM (state dict, legacy 'alpha_fold_networkV7_hs100_nL2_200e_all_prot.pt': real hidden 100 x 2 layers; synthetic 6 x 2)
  V2  BRNN_MtM_lightning checkpoint ('epoch019_val_loss1477.45.ckpt': real hidden 29 x 1 layer + LayerNorm + 1 linear; synthetic 9 x 1)
The package's own modules are loaded from a stub package so the heavy `metapredict/__init__` (meta.py) is not imported.
"""
import os, sys, types
import numpy as np, torch

sdist, out = sys.argv[1], sys.argv[2]
real = len(sys.argv) > 3 and sys.argv[3] == "real"
pkg = types.ModuleType("metapredict"); pkg.__path__ = [os.path.join(sdist, "metapredict")]; sys.modules["metapredict"] = pkg
import metapredict.backend.predictor as P
from metapredict.backend import architectures as arch

SEQS = {
    "p53_TAD": "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGP",
    "asyn": "MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA",
    "ubiquitin": "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG",
    "poly_E": "EEEEEEEEEEEEEEEEEEEEEEEEE",
    "short": "GSAK",
}
MODES = {
    "default": dict(),
    "decimals": dict(return_decimals=True),
    "disorder": dict(return_as_disorder_score=True),
    "disorder_custom": dict(return_as_disorder_score=True, plddt_base=0.2, plddt_top=0.9),
    "unnormalized": dict(normalized=False),
    "unrounded": dict(round_values=False),
    "unnormalized_unrounded": dict(normalized=False, round_values=False),
}

def table(models):
    P.get_model = lambda model_name, params, predictor_path, device: models[model_name.split("_")[1]]
    rows = []
    for ver in models:
        models[ver].eval()
        for name, s in SEQS.items():
            for mode, kw in MODES.items():
                y = P.predict_pLDDT(s, version=ver, **kw)
                rows.append((name, ver, mode, s, y))
    return rows

def fmt(y): return ",".join(f"{float(v):.9g}" for v in y)

if real:
    n = os.path.join(sdist, "metapredict/backend/ppLDDT/networks")
    m1 = arch.BRNN_MtM(20, 100, 2, 1, "cpu"); m1.load_state_dict(torch.load(os.path.join(n, "alpha_fold_networkV7_hs100_nL2_200e_all_prot.pt"), weights_only=True, map_location="cpu"))
    m2 = arch.BRNN_MtM_lightning.from_checkpoint(os.path.join(n, "epoch019_val_loss1477.45.ckpt"), map_location="cpu")
    for name, ver, mode, s, y in table({"V1": m1, "V2": m2}):
        print(f"{name}\t{ver}\t{mode}\t{len(s)}\t{fmt(y)}")
    sys.exit()

def randomise(m, seed, scale):
    g = torch.Generator().manual_seed(seed)
    with torch.no_grad():
        for p in m.parameters():
            p.copy_(torch.randn(p.shape, generator=g) * scale)

m1 = arch.BRNN_MtM(20, 6, 2, 1, "cpu"); randomise(m1, 11, 0.8)
with torch.no_grad():
    m1.fc.weight.mul_(60.0); m1.fc.bias.fill_(52.0)               # V1 raw output is on the 0-100 pLDDT scale (multiplier 1)
hp = dict(input_size=20, lstm_hidden_size=9, num_lstm_layers=1, num_classes=1, problem_type="regression", datatype="residues",
          optimizer_name="SGD", learn_rate=0.1, num_linear_layers=1, use_dropout=False, momentum=0.9950558532837848, batch_size=256)
m2 = arch.BRNN_MtM_lightning(**hp); randomise(m2, 12, 0.9)
with torch.no_grad():
    m2.linear_layers[0].weight.mul_(0.9); m2.linear_layers[0].bias.fill_(0.55)   # V2 raw output is 0-1 (multiplier 100)
m2.layer_norm.weight.data.copy_(1 + 0.3 * torch.randn(18, generator=torch.Generator().manual_seed(13)))
m2.layer_norm.bias.data.copy_(0.2 * torch.randn(18, generator=torch.Generator().manual_seed(14)))

torch.save(m1.state_dict(), os.path.join(out, "metapredict_synth_plddt_v1.pt"))
ckpt = {"epoch": 19, "global_step": 4242, "pytorch-lightning_version": "2.0.4", "state_dict": m2.state_dict(),
        "loops": {"fit_loop": {"epoch_progress": {"total": {"ready": 20, "completed": 19}}}},
        "callbacks": {"ModelCheckpoint": {"best_model_score": 1477.45}}, "optimizer_states": [], "lr_schedulers": [], "hyper_parameters": hp}
torch.save(ckpt, os.path.join(out, "metapredict_synth_plddt_v2.ckpt"))
with open(os.path.join(out, "metapredict_synth_plddt_oracle.tsv"), "w") as f:
    f.write("# name\tversion\tmode\tsequence\tpredict_pLDDT output (unmodified metapredict 3.1.1 predictor.py, torch %s, float32)\n" % torch.__version__)
    for name, ver, mode, s, y in table({"V1": m1, "V2": m2}):
        f.write(f"{name}\t{ver}\t{mode}\t{s}\t{fmt(y)}\n")
print("ok")
