#!/usr/bin/env python3
"""R6-A5: oracle rows (clock<TAB>case<TAB>value<TAB>reference) of the further published clocks, on the deterministic profiles of
../otherclocks/otherclocks_common.py: the unmodified biolearn 0.10.1 ModelGallery (every linear clock, EpiTOC2, MiAge), the authors' R code
(pred.R BLUP, PoAmProjector, EpiMitClocks epiTOC1/epiTOC2, meffonym miage) run in R 4.3.3.
Usage: gen_published_clocks_r6_oracle.py <Data dir> <work dir with pred.R en.coef blup.coef epi/ poam/> <out.tsv>"""
import sys, os, subprocess, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "otherclocks"))
from otherclocks_common import *
from biolearn.data_library import GeoData
from biolearn.model_gallery import ModelGallery

data, work, out = sys.argv[1], sys.argv[2], sys.argv[3]
tables = read_clock_tables(os.path.join(data, "published_clock_coefficients_r6.csv"))
m450 = read_medians(os.path.join(data, "published_clock_450k_medians.csv")); m450.update(read_medians(os.path.join(data, "published_clock_r6_450k_medians.csv")))
mepic = dict(m450); mepic.update(read_medians(os.path.join(data, "published_clock_epic_medians.csv"))); mepic.update(read_medians(os.path.join(data, "published_clock_r6_epic_medians.csv")))
gallery = ModelGallery()
rows = []
def predict(model, frame):
    meta = pd.DataFrame({"age": [40.0] * frame.shape[1], "sex": [1] * frame.shape[1]}, index=frame.columns)
    return model.predict(GeoData(meta, frame))["Predicted"]
names = {"bohlin": "Bohlin", "knight": "Knight", "lee_control": "LeeControl", "lee_robust": "LeeRobust", "lee_refined_robust": "LeeRefinedRobust",
         "mayne": "Mayne", "zhang_mortality": "Zhang_10", "dunedinpoam38": "DunedinPoAm38", "hrsinch_phenoage": "HRSInCHPhenoAge",
         "ying_adaptage": "YingAdaptAge", "ying_causage": "YingCausAge", "ying_damage": "YingDamAge", "epitoc1": "EpiTOC1",
         "stoch": "StocH", "stocp": "StocP", "stocz": "StocZ", "dnamclockcortical": "DNAmClockCortical"}
def patch(model, key):
    # biolearn rounds the Knight intercept to 41.7 (paper's Additional file 3: 41.72579759) and the DunedinPoAm38 one to -0.06929805
    # (the package's sysdata: -0.0692980470852994); the library uses the primary values
    if key in ("knight", "dunedinpoam38"):
        inner = model.clock if hasattr(model, "clock") else model
        inner.coefficients.loc["intercept", "CoefficientTraining"] = tables[key]["(Intercept)"]
    return model
extra = {"epitoc2": "EpiTOC2", "miage": "MiAge"}
cpgs_of = {k: [c for c in tables[k] if c != "(Intercept)"] for k in names}
import pandas as pd2
ep2 = pd.read_csv(os.path.join(data, "published_mitotic_clock_parameters.csv"), comment="#")
cpgs_of["epitoc2"] = list(ep2[ep2.clock == "epitoc2"].cpg); cpgs_of["miage"] = list(ep2[ep2.clock == "miage"].cpg)
miss_inputs = {}
for key, bname in {**names, **extra}.items():
    cpgs = cpgs_of[key]
    cases = {f"full{s}": {c: beta(c, s) for c in cpgs} for s in range(3)}
    cases["miss450"] = {c: (np.nan if miss_kind(c) == "nan" else beta(c, 3)) for c in cpgs if miss_kind(c) != "absent"}
    full = pd.DataFrame(cases).reindex(cpgs)
    complete = [k for k in cases if k.startswith("full")]
    none = patch(gallery.get(bname, imputation_method="none"), key)
    default = patch(gallery.get(bname), key)
    vn = predict(none, full[complete]); vd = predict(default, full[["miss450"]])
    filled_epic = full[["miss450"]].copy(); filled_epic["miss450"] = [mepic[c] if np.isnan(full.loc[c, "miss450"]) else full.loc[c, "miss450"] for c in cpgs]
    ve = predict(none, filled_epic)
    for k in complete: rows.append((key, k, float(vn[k]), "biolearn 0.10.1"))
    rows.append((key, "miss450", float(vd["miss450"]), "biolearn 0.10.1 (sesame_450k hybrid_impute)"))
    rows.append((key, "missepic", float(ve["miss450"]), "biolearn 0.10.1 on the profile completed with the EPIC medians"))
    miss_inputs[key] = full["miss450"]
# authors' epiTOC1 / epiTOC2 (EpiMitClocks) and miage (meffonym) on complete and on missing-CpG ("Skip", na.rm) profiles
def write_matrix(path, key, sample_cols):
    cpgs = cpgs_of[key]
    with open(path, "w") as f:
        f.write("," + ",".join(sample_cols.keys()) + "\n")
        for c in cpgs:
            f.write(c + "," + ",".join("NA" if np.isnan(v[c]) else repr(float(v[c])) for v in sample_cols.values()) + "\n")
for key in ("epitoc1", "epitoc2", "miage"):
    cols = {f"full{s}": {c: beta(c, s) for c in cpgs_of[key]} for s in range(3)}
    cols["skip"] = {c: (miss_inputs[key].get(c, np.nan)) for c in cpgs_of[key]}
    write_matrix(os.path.join(work, f"r6_{key}.csv"), key, cols)
script = f'''
setwd("{work}/epi"); e <- new.env(); load("dataETOC3.rda")
source("epiTOC1.R"); source("epiTOC2.R"); source("miage.r")
rd <- function(k) as.matrix(read.csv(paste0("{work}/r6_", k, ".csv"), row.names = 1, check.names = FALSE))
f <- function(x) formatC(x, digits = 17, format = "g")
m <- rd("epitoc1"); r <- epiTOC1(m); for (n in names(r)) cat("epitoc1\\t", n, "\\t", f(r[[n]]), "\\n", sep = "")
m <- rd("epitoc2"); r <- epiTOC2(m)$tnsc; for (n in names(r)) cat("epitoc2\\t", n, "\\t", f(r[[n]]), "\\n", sep = "")
cf <- read.csv("coefs.csv"); m <- rd("miage")[cf$pred.var, ]
r <- miage(m, b = cf$b, c = cf$c, d = cf$d); names(r) <- colnames(m); for (n in names(r)) cat("miage\\t", n, "\\t", f(r[[n]]), "\\n", sep = "")
'''
res = subprocess.run(["Rscript", "-e", script], capture_output=True, text=True, check=True)
for l in res.stdout.splitlines():
    p = l.split("\t")
    if len(p) == 3:
        rows.append((p[0], "skip" if p[1] == "skip" else p[1], float(p[2]), "authors' R code (EpiMitClocks / meffonym), missing CpGs left out"))
# Zhang 2019 BLUP: the authors' pred.R (BLUP column) on a 3-sample cohort over 6,000 BLUP CpGs + 300 fillers
bl = [l.split()[0] for l in open(os.path.join(work, "blup.coef")).read().strip().split("\n")[2:]]
pick = bl[::53][:6000]
fillers = [f"cgF{i:05d}" for i in range(300)]
probes = [p for p in pick + fillers if fnv1a(p) % 40 != 0]
def zval(p, s):
    if s == 1 and fnv1a(p) % 7 == 0: return None
    if s == 2 and fnv1a(p) % 13 == 0: return None
    return beta(p, s)
mat = [[zval(p, s) for p in probes] for s in range(3)]
with open(os.path.join(work, "blup_in.csv"), "w") as f:
    f.write("," + ",".join(probes) + "\n")
    for s, r in enumerate(mat): f.write(f"S{s}," + ",".join("NA" if v is None else repr(v) for v in r) + "\n")
open(os.path.join(work, "blup_age.txt"), "w").write("ID age\n" + "\n".join(f"S{s} 50" for s in range(3)) + "\n")
subprocess.run(["Rscript", "-e", "m<-as.matrix(read.csv('blup_in.csv',row.names=1,check.names=FALSE)); saveRDS(m,'blup.rds')"], cwd=work, check=True)
subprocess.run(["Rscript", "pred.R", "-i", "blup.rds", "-o", "blup_out.txt", "-a", "blup_age.txt"], cwd=work, check=True, stdout=subprocess.DEVNULL)
for r in [l.split() for l in open(os.path.join(work, "blup_out.txt")).read().strip().split("\n")[1:]]:
    rows.append(("zhang_blup", f"cohort_{r[0]}", float(r[3]), "pred.R (qzhang314) BLUP column"))
# DunedinPoAm38: the package function PoAmProjector, unmodified
gold = list(tables["dunedinpoam38"].keys()); gold.remove("(Intercept)")
extra_p = [f"cgF{i:05d}" for i in range(300)]
names_p = gold + extra_p
S = 6
def vp(p, s):
    h = fnv1a(p)
    if p in set(gold) and s == 5 and h % 3 == 0: return None       # removed sample (too many missing)
    if p in set(gold) and s == 2 and h % 17 == 0: return None      # missing in a few samples -> cohort mean
    if p in set(gold) and h % 29 == 0 and s in (0, 1, 2, 3): return None  # missing in 4 of 5 remaining -> Dunedin model mean
    return beta(p, s)
with open(os.path.join(work, "poam_in.csv"), "w") as f:
    f.write("," + ",".join(f"S{s}" for s in range(S)) + "\n")
    for p in names_p: f.write(p + "," + ",".join("NA" if vp(p, s) is None else repr(vp(p, s)) for s in range(S)) + "\n")
res = subprocess.run(["Rscript", "-e", f'''
e <- new.env(); load("{work}/poam/sysdata.rda"); mPOA_Models <- get("mPOA_Models"); source("{work}/poam/PoAmProjector.R")
b <- as.matrix(read.csv("{work}/poam_in.csv", row.names = 1, check.names = FALSE))
r <- PoAmProjector(b)[[1]]; for (n in names(r)) cat(n, "\\t", ifelse(is.na(r[[n]]), "NA", formatC(r[[n]], digits = 17, format = "g")), "\\n", sep = "")
'''], capture_output=True, text=True, check=True)
for l in res.stdout.splitlines():
    p = l.split("\t")
    if len(p) == 2: rows.append(("dunedinpoam38_cohort", p[0], float("nan") if p[1] == "NA" else float(p[1]), "PoAmProjector (danbelsky/DunedinPoAm38)"))
with open(out, "w", newline="\n") as f:
    f.write("clock\tcase\tvalue\treference\n")
    for r in rows: f.write(f"{r[0]}\t{r[1]}\t{r[2]!r}\t{r[3]}\n")
print(len(rows), "rows")
