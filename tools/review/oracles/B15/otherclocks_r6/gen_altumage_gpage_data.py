#!/usr/bin/env python3
"""R6-A5.4: resources of AltumAge and GP-age from the biolearn 0.10.1 data directory (BSD-3; AltumAge repository MIT) and the Sesame medians of their CpGs.
Copies AltumAge.pt / AltumAge.csv and the six GP-age JSON files, writes gpage_alpha.csv.gz (alpha = (K + (noise + 1e-8) I)^-1 Y, GPy
ExactGaussianInference) and, with the R script otherclocks/sesame_medians_for_cpgs.R, the r6b median files. Documented in B15.md F236-F237.
The inline steps of the session are reproduced here: see the comments."""
import gzip, json, numpy as np, scipy.linalg as sl
B = "biolearn/data/"        # the installed biolearn package
D = "src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/Data/"
out = []
for tag, fn in (("10", "10_cpgs"), ("30", "30_cpgs"), ("71", "71_cpgs"), ("a", "a"), ("b", "b"), ("c", "c")):
    d = json.load(gzip.open(B + f"GP-age_model_{fn}.json.zip"))
    X = np.array(d["X"]); Y = np.array(d["Y"]); k = d["kernel"]
    var, ls, noise = k["variance"][0], k["lengthscale"][0], d["likelihood"]["variance"][0]
    sq = np.sum(X * X, 1); r2 = np.clip(-2 * X @ X.T + sq[:, None] + sq[None, :], 0, None); np.fill_diagonal(r2, 0)
    K = var * np.exp(-0.5 * r2 / ls ** 2); K[np.diag_indices(len(X))] += noise + 1e-8
    out.append((tag, sl.cho_solve(sl.cho_factor(K, lower=True), Y).ravel()))
with gzip.open(D + "gpage_alpha.csv.gz", "wt", newline="\n") as f:
    f.write("# GP-age: alpha = (K + (noise + 1e-8) I)^-1 Y of every model (GPy ExactGaussianInference: Ky = K + (variance + 1e-8) I, alpha = dpotrs(chol(Ky), Y)), numpy / LAPACK float64. model,index,alpha\n")
    for tag, a in out:
        for i, v in enumerate(a): f.write(f"{tag},{i},{float(v)!r}\n")
