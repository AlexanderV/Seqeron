#!/usr/bin/env python3
"""Oracle for DisorderPredictor.PredictMetapredictAll / PercentDisorder / the FASTA batch functions (audit R5-A10).

usage: gen_all_oracle.py <metapredict-sdist-dir> <testdata-dir>
(needs the SYNTHETIC networks written by gen_oracle.py / gen_plddt_oracle.py in <testdata-dir>, torch, numpy, scipy, matplotlib, tqdm, protfasta, getSequence)

Imports the UNMODIFIED metapredict 3.1.1 package (metapredict/meta.py) from the sdist and replaces only
`metapredict.backend.predictor.get_model` by the five synthetic seeded networks (no third-party weights): then runs the public
`predict_all`, `percent_disorder` (both modes), `predict_disorder_fasta` and `predict_pLDDT_fasta` (protfasta 0.1.28 read_fasta with
invalid_sequence_action='convert'). Writes
  metapredict_synth_all_oracle.tsv       predict_all: name, sequence, then the five arrays (pLDDT V1, pLDDT V2, disorder V1, V2, V3)
  metapredict_synth_percent_oracle.tsv   percent_disorder: name, version, mode, threshold ('default' or value), sequence, percent
  metapredict_synth_fasta.fasta          messy input FASTA (lower case, B/U/X/Z, '*', '-', blanks, multi-line, header with spaces)
  metapredict_synth_fasta_oracle.tsv     predict_disorder_fasta (V1/V2/V3) and predict_pLDDT_fasta (V1/V2): header, version, kind, converted sequence, values
"""
import os, sys
import numpy as np, torch

sdist, out = sys.argv[1], sys.argv[2]
sys.path.insert(0, sdist)
import metapredict.meta as M
import metapredict.backend.predictor as P
from metapredict.backend import architectures as arch

def load_models():
    m = {}
    m["disorder_V1"] = arch.BRNN_MtM(20, 5, 1, 1, "cpu"); m["disorder_V1"].load_state_dict(torch.load(os.path.join(out, "metapredict_synth_v1.pt"), weights_only=False, map_location="cpu"))
    m["disorder_V2"] = arch.BRNN_MtM(20, 10, 2, 1, "cpu"); m["disorder_V2"].load_state_dict(torch.load(os.path.join(out, "metapredict_synth_v2.pt"), weights_only=True, map_location="cpu"))
    m["disorder_V3"] = arch.BRNN_MtM_lightning.from_checkpoint(os.path.join(out, "metapredict_synth_v3.ckpt"))
    m["pLDDT_V1"] = arch.BRNN_MtM(20, 6, 2, 1, "cpu"); m["pLDDT_V1"].load_state_dict(torch.load(os.path.join(out, "metapredict_synth_plddt_v1.pt"), weights_only=True, map_location="cpu"))
    m["pLDDT_V2"] = arch.BRNN_MtM_lightning.from_checkpoint(os.path.join(out, "metapredict_synth_plddt_v2.ckpt"))
    for v in m.values(): v.eval()
    return m

models = load_models()
P.get_model = lambda model_name, params, predictor_path, device: models[model_name]

SEQS = {
    "p53_TAD": "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGP",
    "asyn": "MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA",
    "ubiquitin": "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG",
    "poly_E": "EEEEEEEEEEEEEEEEEEEEEEEEE",
    "short": "GSAK",
    "chimera_a": "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG" + "EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE" + "MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA",
    "chimera_b": "GSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGS" + "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG" + "SGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGS",
    "lower_mix": "acdefghiklmnpqrstvwyACDEFGHIKLMNPQRSTVWY",
}
def fmt(y): return ",".join(f"{float(v):.9g}" for v in y)

with open(os.path.join(out, "metapredict_synth_all_oracle.tsv"), "w") as f:
    f.write("# name\tsequence\tpredict_all tuple: pLDDT V1, pLDDT V2 (0-1), disorder V1, V2, V3 (unmodified metapredict 3.1.1 meta.predict_all, torch %s)\n" % torch.__version__)
    for n, s in SEQS.items():
        r = M.predict_all(s)
        f.write(f"{n}\t{s}\t" + "\t".join(fmt(a) for a in r) + "\n")

with open(os.path.join(out, "metapredict_synth_percent_oracle.tsv"), "w") as f:
    f.write("# name\tversion\tmode\tthreshold\tsequence\tpercent_disorder (unmodified metapredict 3.1.1 meta.percent_disorder)\n")
    for n, s in SEQS.items():
        for v in ("V1", "V2", "V3"):
            for mode in ("threshold", "disorder_domains"):
                for thr in (None, 0.3, 0.7):
                    p = M.percent_disorder(s, disorder_threshold=thr, mode=mode, version=v)
                    f.write(f"{n}\t{v}\t{mode}\t{'default' if thr is None else thr}\t{s}\t{float(p)!r}\n")

FASTA = """>sp|TEST1|messy one OS=Homo sapiens
mkvlaagivgl
LASC*
>test2 mixed ambiguity
AXBZU-EKR AAG
GPSW
>test3
MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGP
>test4 short
GSAK
"""
open(os.path.join(out, "metapredict_synth_fasta.fasta"), "w").write(FASTA)
path = os.path.join(out, "metapredict_synth_fasta.fasta")
with open(os.path.join(out, "metapredict_synth_fasta_oracle.tsv"), "w") as f:
    f.write("# header\tversion\tkind\tconverted sequence\tvalues (unmodified meta.predict_disorder_fasta / predict_pLDDT_fasta, invalid_sequence_action='convert', default normalisation / rounding)\n")
    for v in ("V1", "V2", "V3"):
        for h, (s, y) in M.predict_disorder_fasta(path, version=v, show_progress_bar=False).items():
            f.write(f"{h}\t{v}\tdisorder\t{s}\t{fmt(y)}\n")
    for v in ("V1", "V2"):
        for h, (s, y) in M.predict_pLDDT_fasta(path, pLDDT_version=v, show_progress_bar=False).items():
            f.write(f"{h}\t{v}\tpLDDT\t{s}\t{fmt(y)}\n")
print("ok")
