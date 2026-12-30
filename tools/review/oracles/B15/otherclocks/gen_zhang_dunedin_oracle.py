#!/usr/bin/env python3
"""R5-A7: oracle rows of Zhang 2019 (the authors' pred.R, unmodified) and DunedinPACE (the official R package function PACEProjector,
unmodified, with preprocessCore built from source) on deterministic synthetic profiles (see otherclocks_common.py).
Usage: gen_zhang_dunedin_oracle.py <work dir> <out.tsv>
<work dir> must hold: pred.R, en.coef, blup.coef (qzhang314/DNAm-based-age-predictor), PACEProjector.R, dp_sysdata.rda (danbelsky/DunedinPACE),
and an R library dir `rlib` with preprocessCore. Rscript must be on PATH."""
import sys, os, subprocess, csv, gzip
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from otherclocks_common import *

work, out = sys.argv[1], sys.argv[2]
rows = []

# ---------------- Zhang 2019 ----------------
en = [l.split()[0] for l in open(os.path.join(work, "en.coef")).read().strip().split("\n")[1:] if not l.startswith("Intercept")]
fillers = [f"cgF{i:05d}" for i in range(300)]
probes = [p for p in en + fillers if fnv1a(p) % 40 != 0]          # probes absent from every sample
def zval(p, s):
    if s == 1 and fnv1a(p) % 7 == 0: return None
    if s == 2 and fnv1a(p) % 13 == 0: return None
    return beta(p, s)
mat = [[zval(p, s) for p in probes] for s in range(3)]
mat.append(list(mat[0]))                                           # duplicate of sample 0 = the single-sample case
with open(os.path.join(work, "zhang_in.csv"), "w") as f:
    f.write("," + ",".join(probes) + "\n")
    for s, r in enumerate(mat):
        f.write(f"S{s}," + ",".join("NA" if v is None else repr(v) for v in r) + "\n")
with open(os.path.join(work, "zhang_age.txt"), "w") as f:
    f.write("ID age\n" + "\n".join(f"S{s} 50" for s in range(4)) + "\n")
subprocess.run(["Rscript", "-e",
    "m<-as.matrix(read.csv('zhang_in.csv',row.names=1,check.names=FALSE)); saveRDS(m,'zhang.rds')"], cwd=work, check=True)
subprocess.run(["Rscript", "pred.R", "-i", "zhang.rds", "-o", "zhang_out.txt", "-a", "zhang_age.txt"], cwd=work, check=True,
               stdout=subprocess.DEVNULL)
zout = [l.split() for l in open(os.path.join(work, "zhang_out.txt")).read().strip().split("\n")[1:]]
for r in zout[:3]:
    rows.append(("zhang_en", f"cohort_{r[0]}", float(r[2]), "pred.R (qzhang314)"))
# the cohort of four contains sample 0 twice: pred.R's per-probe mean is unchanged, so S3 equals S0 of a cohort of {S0,S1,S2,S0}
# (the single-sample answer is obtained from a cohort of two identical samples)
with open(os.path.join(work, "zhang_in1.csv"), "w") as f:
    f.write("," + ",".join(probes) + "\n")
    for s in range(2):
        f.write(f"S{s}," + ",".join("NA" if v is None else repr(v) for v in mat[0]) + "\n")
subprocess.run(["Rscript", "-e", "m<-as.matrix(read.csv('zhang_in1.csv',row.names=1,check.names=FALSE)); saveRDS(m,'zhang1.rds')"], cwd=work, check=True)
with open(os.path.join(work, "zhang_age1.txt"), "w") as f:
    f.write("ID age\nS0 50\nS1 50\n")
subprocess.run(["Rscript", "pred.R", "-i", "zhang1.rds", "-o", "zhang_out1.txt", "-a", "zhang_age1.txt"], cwd=work, check=True,
               stdout=subprocess.DEVNULL)
z1 = [l.split() for l in open(os.path.join(work, "zhang_out1.txt")).read().strip().split("\n")[1:]]
rows.append(("zhang_en", "single_S0", float(z1[0][2]), "pred.R (qzhang314), two identical samples"))

# ---------------- DunedinPACE ----------------
gold = [l.split(",")[0] for l in gzip.open(os.path.join(work, "dunedinpace_gold_standard_means.csv.gz"), "rt").read().strip().split("\n")[1:]]
extra = [f"cgF{i:05d}" for i in range(300)]
def write_matrix(path, names, values):
    with open(path, "w") as f:
        f.write("," + ",".join(f"S{s}" for s in range(len(values[0]))) + "\n")
        for n, v in zip(names, values):
            f.write(n + "," + ",".join("NA" if x is None else repr(x) for x in v) + "\n")

S = 5
# case A: complete cohort; 300 extra non-gold probes
namesA = gold + extra
valsA = [[beta(p, s) for s in range(S)] for p in namesA]
write_matrix(os.path.join(work, "dp_A.csv"), namesA, valsA)
# case B: gold probes with fnv % 101 == 0 absent; fnv % 53 == 0 NaN in sample 2; sample 4 NaN where fnv % 3 == 0 (removed sample);
#         fnv % 211 == 0 NaN in samples 0, 1, 3 (present in 1 of the 4 remaining -> Dunedin model mean or the package's NA)
namesB = [p for p in namesA if not (p in set(gold) and fnv1a(p) % 101 == 0)]
def vb(p, s):
    h = fnv1a(p)
    if s == 4 and h % 3 == 0: return None
    if s == 2 and h % 53 == 0: return None
    if s in (0, 1, 3) and h % 211 == 0: return None
    return beta(p, s)
valsB = [[vb(p, s) for s in range(S)] for p in namesB]
write_matrix(os.path.join(work, "dp_B.csv"), namesB, valsB)
# case C: EPICv2 style ids: gold probes get "_TC21"; probes with fnv % 10 == 0 also get a "_BC21" replicate; NaN in one replicate for fnv % 20 == 0
namesC, valsC = [], []
for p in gold[:20000]:
    h = fnv1a(p)
    namesC.append(p + "_TC21")
    valsC.append([None if (h % 20 == 0 and s == 1) else beta(p + "_TC21", s) for s in range(3)])
    if h % 10 == 0:
        namesC.append(p + "_BC21")
        valsC.append([beta(p + "_BC21", s) for s in range(3)])
write_matrix(os.path.join(work, "dp_C.csv"), namesC, valsC)
rscript = r'''
.libPaths(c("rlib", .libPaths()))
library(preprocessCore)
e <- new.env(); load("dp_sysdata.rda", e); mPACE_Models <- e$mPACE_Models
source("PACEProjector.R")
for (case in c("A", "B", "C")) {
  m <- as.matrix(read.csv(paste0("dp_", case, ".csv"), row.names = 1, check.names = FALSE))
  r <- PACEProjector(m)
  cat(sprintf("dunedin_pace\t%s_%s\t%s\tPACEProjector (danbelsky)\n", case, names(r$DunedinPACE), ifelse(is.na(r$DunedinPACE), "NaN", sprintf("%.17g", r$DunedinPACE))), file = "dp_out.tsv", append = TRUE, sep = "")
}
'''
open(os.path.join(work, "run_dp.R"), "w").write(rscript)
if os.path.exists(os.path.join(work, "dp_out.tsv")): os.remove(os.path.join(work, "dp_out.tsv"))
subprocess.run(["Rscript", "run_dp.R"], cwd=work, check=True, stdout=subprocess.DEVNULL)
with open(os.path.join(work, "dp_out.tsv")) as f:
    for l in f:
        c = l.rstrip("\n").split("\t")
        rows.append((c[0], c[1], float(c[2]), c[3]))

with open(out, "w", newline="\n") as f:
    for r in rows:
        f.write(f"{r[0]}\t{r[1]}\t{r[2]!r}\t{r[3]}\n")
print(len(rows), "rows")
