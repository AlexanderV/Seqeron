#!/usr/bin/env python3
"""Oracle for DisorderPredictor.PredictMetapredict (audit R3-A10).

usage: gen_oracle.py <metapredict-sdist-dir> <out-dir> [real]

Uses the UNMODIFIED metapredict 3.1.1 architectures.py (BRNN_MtM, BRNN_MtM_lightning) and its own one_hot() / np.clip(0, 1).
Default mode writes SYNTHETIC networks (seeded torch init, own weights -- no third-party weights are redistributed) in the three
container formats of the real files (V1 legacy pickle, V2 zip state dict, V3 pytorch-lightning-style zip checkpoint with extra
entries) plus metapredict_synth_oracle.tsv (name, version, sequence, comma-separated float32 raw outputs).
Mode 'real' prints the same table for the real networks found in the sdist (parity record for the Evidence; not committed).
"""
import importlib.util, os, sys
import numpy as np, torch

sdist, out = sys.argv[1], sys.argv[2]
real = len(sys.argv) > 3 and sys.argv[3] == "real"
spec = importlib.util.spec_from_file_location("arch", os.path.join(sdist, "metapredict/backend/architectures.py"))
arch = importlib.util.module_from_spec(spec); spec.loader.exec_module(arch)
spec = importlib.util.spec_from_file_location("enc", os.path.join(sdist, "metapredict/backend/encode_sequence.py"))
enc = importlib.util.module_from_spec(spec); spec.loader.exec_module(enc)

SEQS = {
    "p53_TAD": "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGP",
    "asyn": "MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA",
    "ubiquitin": "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG",
    "poly_E": "EEEEEEEEEEEEEEEEEEEEEEEEE",
    "short": "GSAK",
    "lower_mix": "acdefghiklmnpqrstvwyACDEFGHIKLMNPQRSTVWY",
}

def run(model, seq):
    x = enc.one_hot(seq).view(1, len(seq), -1)
    with torch.no_grad():
        return model(x.float()).numpy()[0, :, 0]

def table(models):
    rows = []
    for ver, m in models.items():
        m.eval()
        for name, s in SEQS.items():
            rows.append((name, ver, s, run(m, s)))
    return rows

if real:
    n = os.path.join(sdist, "metapredict/backend/networks")
    m1 = arch.BRNN_MtM(20, 5, 1, 1, "cpu"); m1.load_state_dict(torch.load(os.path.join(n, "meta_predict_disorder_100e_v1.pt"), weights_only=False, map_location="cpu"))
    m2 = arch.BRNN_MtM(20, 10, 2, 1, "cpu"); m2.load_state_dict(torch.load(os.path.join(n, "metameta_2_7_22_nl2_hs20_b32_V3.pt"), weights_only=True, map_location="cpu"))
    m3 = arch.BRNN_MtM_lightning.from_checkpoint(os.path.join(n, "epoch099_val_loss1107.08.ckpt"))
    for name, ver, s, y in table({"V1": m1, "V2": m2, "V3": m3}):
        print(f"{name}\t{ver}\t{len(s)}\t" + ",".join(f"{v:.9g}" for v in y))
    sys.exit()

os.makedirs(out, exist_ok=True)
def randomise(m, seed, scale):
    g = torch.Generator().manual_seed(seed)
    with torch.no_grad():
        for p in m.parameters():
            p.copy_(torch.randn(p.shape, generator=g) * scale)

m1 = arch.BRNN_MtM(20, 5, 1, 1, "cpu");  randomise(m1, 1, 0.9)
m2 = arch.BRNN_MtM(20, 10, 2, 1, "cpu"); randomise(m2, 2, 0.6)
hp = dict(input_size=20, lstm_hidden_size=12, num_lstm_layers=2, num_classes=1, problem_type="regression", datatype="residues",
          optimizer_name="SGD", learn_rate=0.0142, batch_size=256, min_epoch=20, max_epoch=100, num_linear_layers=1,
          gradient_clip_val=1, direction="minimize", monitor="epoch_val_loss", momentum=0.99)
m3 = arch.BRNN_MtM_lightning(**hp); randomise(m3, 3, 1.0)
with torch.no_grad():
    m3.linear_layers[0].weight.mul_(0.25); m3.linear_layers[0].bias.mul_(0.25)   # keep outputs O(1): float32 error stays ~1e-7
m3.layer_norm.weight.data.copy_(1 + 0.3 * torch.randn(24, generator=torch.Generator().manual_seed(4)))
m3.layer_norm.bias.data.copy_(0.2 * torch.randn(24, generator=torch.Generator().manual_seed(5)) + 0.5)

torch.save(m1.state_dict(), os.path.join(out, "metapredict_synth_v1.pt"), _use_new_zipfile_serialization=False)
torch.save(m2.state_dict(), os.path.join(out, "metapredict_synth_v2.pt"))
ckpt = {"epoch": 99, "global_step": 12345, "pytorch-lightning_version": "2.1.3", "state_dict": m3.state_dict(),
        "loops": {"fit_loop": {"epoch_progress": {"total": {"ready": 100, "completed": 99}, "current": {"ready": 100, "started": None}}}},
        "callbacks": {"ModelCheckpoint": {"best_model_score": 1107.08, "best_k_models": {"x": 1107.08}}},
        "optimizer_states": [{"state": {0: {"momentum_buffer": torch.zeros(3, 2)}}, "param_groups": [{"lr": 0.0142, "nesterov": False, "params": [0, 1, 2]}]}],
        "lr_schedulers": [], "MixedPrecision": None, "hparams_name": "kwargs", "hyper_parameters": hp}
torch.save(ckpt, os.path.join(out, "metapredict_synth_v3.ckpt"))
rows = table({"V1": m1, "V2": m2, "V3": m3})
with open(os.path.join(out, "metapredict_synth_oracle.tsv"), "w") as f:
    f.write("# name\tversion\tsequence\traw float32 outputs (unmodified metapredict 3.1.1 architectures.py, torch %s)\n" % torch.__version__)
    for name, ver, s, y in rows:
        f.write(f"{name}\t{ver}\t{s}\t" + ",".join(f"{v:.9g}" for v in y) + "\n")
print("ok", torch.__version__)
