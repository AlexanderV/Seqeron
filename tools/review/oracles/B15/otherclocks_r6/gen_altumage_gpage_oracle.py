#!/usr/bin/env python3
"""R6-A5.4: oracle rows (clock, case, value, reference) of AltumAge (the unmodified biolearn 0.10.1 ModelGallery with torch) and GP-age
(GPy's prediction formula: mean = variance * exp(-r^2 / 2 l^2) @ (K + (noise + 1e-8) I)^-1 y with numpy / scipy; GPy 1.13 does not import under numpy 2.5)
on the deterministic profiles of ../otherclocks/otherclocks_common.py.
Usage: gen_altumage_gpage_oracle.py <Data dir> <out.tsv>"""
import sys, os, gzip, json, warnings
import numpy as np, pandas as pd, scipy.linalg as sl
warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "otherclocks"))
from otherclocks_common import *
from biolearn.data_library import GeoData
from biolearn.model_gallery import ModelGallery
from biolearn.model import model_definitions

data, out = sys.argv[1], sys.argv[2]
def meds(*names):
    m = {}
    for n in names: m.update(read_medians(os.path.join(data, n)))
    return m
m450 = meds("published_clock_450k_medians.csv", "published_clock_r6_450k_medians.csv", "published_clock_r6b_450k_medians.csv")
mepic = dict(m450); mepic.update(meds("published_clock_epic_medians.csv", "published_clock_r6_epic_medians.csv", "published_clock_r6b_epic_medians.csv"))
gallery = ModelGallery()
rows = []
def predict(model, frame):
    # AltumAgeModel.predict squeezes a single sample to a scalar (pandas then fails): two identical copies are predicted
    if frame.shape[1] == 1:
        frame = pd.concat([frame, frame.rename(columns=lambda c: c + "_copy")], axis=1)
    meta = pd.DataFrame({"age": [40.0] * frame.shape[1], "sex": [1] * frame.shape[1]}, index=frame.columns)
    return model.predict(GeoData(meta, frame))["Predicted"]

# ---- AltumAge ----
scaling = pd.read_csv(os.path.join(data, "altumage_scaling.csv"), index_col=0)
cpgs = list(scaling.index)
cases = {f"full{s}": {c: beta(c, s) for c in cpgs} for s in range(3)}
cases["miss450"] = {c: (np.nan if miss_kind(c) == "nan" else beta(c, 3)) for c in cpgs if miss_kind(c) != "absent"}
full = pd.DataFrame(cases).reindex(cpgs)
complete = [k for k in cases if k.startswith("full")]
for k, v in predict(gallery.get("AltumAge", imputation_method="none"), full[complete]).items(): rows.append(("altumage", k, float(v), "biolearn 0.10.1"))
rows.append(("altumage", "miss450", float(predict(gallery.get("AltumAge"), full[["miss450"]])["miss450"]), "biolearn 0.10.1 (sesame_450k hybrid_impute)"))
filled = full[["miss450"]].copy(); filled["miss450"] = [mepic[c] if np.isnan(full.loc[c, "miss450"]) else full.loc[c, "miss450"] for c in cpgs]
rows.append(("altumage", "missepic", float(predict(gallery.get("AltumAge", imputation_method="none"), filled)["miss450"]), "biolearn 0.10.1 on the profile completed with the EPIC medians"))
# biolearn's altumage_center imputation fills only CpGs that are absent from the data (NaN values become 0 in the model): a profile without NaN
absent_only = pd.DataFrame({"abs450": {c: beta(c, 3) for c in cpgs if miss_kind(c) != "absent"}})
rows.append(("altumage", "abs_center", float(predict(gallery.get("AltumAge", imputation_method="altumage_center"), absent_only)["abs450"]), "biolearn 0.10.1 (altumage_center), absent CpGs"))
rows.append(("altumage", "abs_none", float(predict(gallery.get("AltumAge", imputation_method="none"), absent_only)["abs450"]), "biolearn 0.10.1 (none: absent -> 0)"))
rows.append(("altumage", "miss_none", float(predict(gallery.get("AltumAge", imputation_method="none"), full[["miss450"]])["miss450"]), "biolearn 0.10.1 (none: NaN -> 0)"))

# ---- GP-age ----
B = os.path.dirname(__import__("biolearn").__file__) + "/data/"
sites = {"10": "GPAge10", "30": "GPAge30", "71": "GPAge71", "a": "GPAgeA", "b": "GPAgeB", "c": "GPAgeC"}
files = {"10": "10_cpgs", "30": "30_cpgs", "71": "71_cpgs", "a": "a", "b": "b", "c": "c"}
for tag, name in sites.items():
    d = json.load(gzip.open(B + f"GP-age_model_{files[tag]}.json.zip"))
    X = np.array(d["X"]); Y = np.array(d["Y"]); k = d["kernel"]
    var, ls, noise = k["variance"][0], k["lengthscale"][0], d["likelihood"]["variance"][0]
    cp = model_definitions[name]["model"]["sites"]
    sq = np.sum(X * X, 1); r2 = np.clip(-2 * X @ X.T + sq[:, None] + sq[None, :], 0, None); np.fill_diagonal(r2, 0)
    K = var * np.exp(-0.5 * r2 / ls ** 2); K[np.diag_indices(len(X))] += noise + 1e-8
    alpha = sl.cho_solve(sl.cho_factor(K, lower=True), Y).ravel(); del K, r2
    def pred(x):
        xs = np.asarray(x)[None, :]
        r2 = np.clip(-2 * xs @ X.T + np.sum(xs * xs, 1)[:, None] + sq[None, :], 0, None)
        return float((var * np.exp(-0.5 * r2 / ls ** 2) @ alpha)[0])
    for s in range(3): rows.append((f"gpage_{tag}", f"full{s}", float(pred([beta(c, s) for c in cp])), "GPy formula (numpy)"))
    miss = {c: (np.nan if miss_kind(c) == "nan" else beta(c, 3)) for c in cp if miss_kind(c) != "absent"}
    rows.append((f"gpage_{tag}", "miss450", pred([miss[c] if c in miss and not np.isnan(miss[c]) else m450[c] for c in cp]), "GPy formula on the profile completed with the Sesame 450K medians (biolearn hybrid_impute)"))
    rows.append((f"gpage_{tag}", "missepic", pred([miss[c] if c in miss and not np.isnan(miss[c]) else mepic[c] for c in cp]), "GPy formula on the profile completed with the EPIC medians"))
    tm = X.mean(axis=0)
    rows.append((f"gpage_{tag}", "skip", pred([miss[c] if c in miss and not np.isnan(miss[c]) else tm[i] for i, c in enumerate(cp)]), "biolearn GPAgeModel with imputation none: training mean"))
with open(out, "w", newline="\n") as f:
    f.write("clock\tcase\tvalue\treference\n")
    for r in rows: f.write(f"{r[0]}\t{r[1]}\t{r[2]!r}\t{r[3]}\n")
print(len(rows), "rows")
