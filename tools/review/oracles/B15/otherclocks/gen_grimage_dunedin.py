#!/usr/bin/env python3
"""R5-A7.3: builds Data/grimage_coefficients.csv (from biolearn 0.10.1 GrimAgeV1/V2.csv) and the two DunedinPACE tables
(from the official R package's sysdata.rda exported by export_dunedinpace.R).
Usage: gen_grimage_dunedin.py <biolearn data dir> <dp_weights.csv> <dp_gold.csv> <outdir>"""
import sys, pandas as pd, gzip, shutil
bl, dpw, dpg, out = sys.argv[1:5]
a = pd.read_csv(f"{bl}/GrimAgeV1.csv"); b = pd.read_csv(f"{bl}/GrimAgeV2.csv")
with open(f"{out}/grimage_coefficients.csv", "w", newline="\n") as f:
    f.write("# GrimAge (Lu 2019, V1) and GrimAge2 (Lu 2022, V2) tables; provenance and licence: Data/grimage_coefficients.LICENSE.md\n")
    f.write("version,section,term,coefficient\n")
    # V1 and V2 carry different digit counts for the shared surrogates (e.g. 1975.79838 vs 1975.79838006581): both kept verbatim
    for tag, d in (("v1", a), ("v2", b)):
        for sec in d["Y.pred"].unique():
            for _, r in d[d["Y.pred"] == sec].iterrows():
                f.write(f"{tag},{sec},{r['var']},{r['beta']!r}\n")
w = pd.read_csv(dpw)
with open(f"{out}/dunedinpace_model.csv", "w", newline="\n") as f:
    f.write("# DunedinPACE model (official R package danbelsky/DunedinPACE R/sysdata.rda, mPACE_Models): probe,weight,model_mean. Row '(Intercept)' = model_intercept.\n")
    f.write("probe,weight,model_mean\n")
    f.write("(Intercept),-1.9498585554021499,\n")
    for _, r in w.iterrows():
        f.write(f"{r['probe']},{r['weight']!r},{r['model_mean']!r}\n")
g = pd.read_csv(dpg)
with gzip.open(f"{out}/dunedinpace_gold_standard_means.csv.gz", "wt", newline="\n") as f:
    f.write("probe,mean\n")
    for _, r in g.iterrows():
        f.write(f"{r['probe']},{r['mean']!r}\n")
