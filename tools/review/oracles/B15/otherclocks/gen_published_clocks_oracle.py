#!/usr/bin/env python3
"""R5-A7: oracle rows for the linear published clocks and GrimAge from the unmodified biolearn 0.10.1 models.
Usage: gen_published_clocks_oracle.py <Data dir of Seqeron.Genomics.Annotation> <out dir>
Writes <out>/published_clocks_biolearn.tsv (clock, case, value) and <out>/pedbe_inputs.csv (filled inputs for the R script)."""
import sys, os, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(__file__))
from otherclocks_common import *
from biolearn.data_library import GeoData
from biolearn.model_gallery import ModelGallery

data, out = sys.argv[1], sys.argv[2]
tables = read_clock_tables(os.path.join(data, "published_clock_coefficients.csv"))
m450 = read_medians(os.path.join(data, "published_clock_450k_medians.csv"))
mepic = dict(m450); mepic.update(read_medians(os.path.join(data, "published_clock_epic_medians.csv")))
gallery = ModelGallery()
rows = []
bl_name = {"hannum": "Hannum", "weidner": "Weidner", "vidal_bralo": "VidalBralo", "lin": "Lin", "dnamtl": "DNAmTL", "pedbe": "PEDBE"}

def predict(model, frame):
    meta = pd.DataFrame({"age": [40.0] * frame.shape[1], "sex": [1] * frame.shape[1]}, index=frame.columns)
    return model.predict(GeoData(meta, frame))["Predicted"]

pedbe_inputs = {}
for clock, bname in bl_name.items():
    cpgs = [c for c in tables[clock] if c != "(Intercept)"]
    cases = {}
    for s in range(3):
        cases[f"full{s}"] = {c: beta(c, s) for c in cpgs}
    s = 3
    cases["miss450"] = {c: (np.nan if miss_kind(c) == "nan" else beta(c, s)) for c in cpgs if miss_kind(c) != "absent"}
    full = pd.DataFrame(cases).reindex(cpgs)
    # complete cases (no imputation needed) and the missing case imputed with the 450K medians through biolearn's own default
    complete = [k for k in cases if k.startswith("full")]
    model_none = gallery.get(bname, imputation_method="none")
    model_default = gallery.get(bname)             # sesame_450k hybrid_impute
    vals_none = predict(model_none, full[complete])
    vals_default = predict(model_default, full[["miss450"]])
    # EPIC variant: biolearn model without imputation on the profile completed by the (completed) EPIC medians
    filled_epic = full[["miss450"]].copy()
    filled_epic["miss450"] = [mepic[c] if np.isnan(full.loc[c, "miss450"]) else full.loc[c, "miss450"] for c in cpgs]
    vals_epic = predict(model_none, filled_epic)
    filled450 = full[["miss450"]].copy()
    filled450["miss450"] = [m450[c] if np.isnan(full.loc[c, "miss450"]) else full.loc[c, "miss450"] for c in cpgs]
    if clock == "pedbe":
        # biolearn applies anti_trafo(sum - 2.1) with the rounded intercept: the oracle of PedBE is the authors' script (R); the
        # inputs are written here and the R script appends the rows.
        pedbe_inputs = {**{k: full[k] for k in complete}, "miss450": filled450["miss450"], "missepic": filled_epic["miss450"]}
        continue
    for k in complete:
        rows.append((clock, k, vals_none[k]))
    rows.append((clock, "miss450", vals_default["miss450"]))
    rows.append((clock, "missepic", vals_epic["miss450"]))
    # also: the table's own number of CpGs that were absent / NaN (so the test can assert that the case is non-trivial)
pd.DataFrame(pedbe_inputs).to_csv(os.path.join(out, "pedbe_inputs.csv"))

# GrimAge V1 / V2: cohort of 3 complete samples (no imputation; AgeAccelGrim = residual of that 3-sample regression) and sample s3 alone with absent / NaN
# CpGs under biolearn's default Sesame-450K hybrid imputation (one sample: every missing CpG takes the reference median). (A 4-sample cohort would
# change the imputation of the complete samples too: a CpG measured in 3 of 4 samples is below hybrid_impute's 0.8 threshold.)
ages = [35.5, 62.0, 80.25, 47.0]; sexes = [0, 1, 0, 1]   # biolearn: sex 0 = female
import csv as _csv
gr = {}
for r in _csv.reader(l for l in open(os.path.join(data, "grimage_coefficients.csv")) if not l.startswith("#")):
    if r[0] != "version" and r[2].startswith("cg"):
        gr.setdefault(r[0], set()).add(r[2])
for ver, name in (("v1", "GrimAgeV1"), ("v2", "GrimAgeV2")):
    cpgs = sorted(gr[ver])
    cols = {f"s{s}": {c: beta(c, s) for c in cpgs} for s in range(3)}
    frame = pd.DataFrame(cols).reindex(cpgs)
    meta = pd.DataFrame({"age": ages[:3], "sex": sexes[:3]}, index=list(frame.columns))
    res = gallery.get(name, imputation_method="none").predict(GeoData(meta, frame.copy()))
    frame3 = pd.DataFrame({"s3": {c: (np.nan if miss_kind(c) == "nan" else beta(c, 3)) for c in cpgs if miss_kind(c) != "absent"}}).reindex(cpgs)
    meta3 = pd.DataFrame({"age": [ages[3]], "sex": [sexes[3]]}, index=["s3"])
    res3 = gallery.get(name).predict(GeoData(meta3, frame3.copy()))
    for sname, r in list(res.iterrows()) + list(res3.iterrows()):
        rows.append((f"grimage_{ver}", f"{sname}_DNAmGrimAge", r["DNAmGrimAge"]))
        if sname != "s3":
            rows.append((f"grimage_{ver}", f"{sname}_AgeAccelGrim", r["AgeAccelGrim"]))
        for comp in [c for c in res.columns if c.startswith("DNAm") and c != "DNAmGrimAge"]:
            rows.append((f"grimage_{ver}", f"{sname}_{comp}", r[comp]))

with open(os.path.join(out, "published_clocks_biolearn.tsv"), "w", newline="\n") as f:
    for clock, case, v in rows:
        f.write(f"{clock}\t{case}\t{float(v)!r}\tbiolearn\n")
print(len(rows), "rows")
