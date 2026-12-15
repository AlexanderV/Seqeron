"""Generator of Data/u12_typing_model.txt + 5-fold cross-validation report (pure Python + numpy for the report).

usage: python3 -I u12_train.py U12.fasta U2_sample.fasta OUT_MODEL.txt OUT_REPORT.json
Reproducibility: seed 20201215 (U12 folds), 20201216 (U2 folds); see u12_model.py for all constants.
"""
import sys, os, json, hashlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from u12_model import *
import numpy as np

SEED = 20201215; K = 5
MAX_FP = 3  # operating point: specificity >= 99.99% on held-out U2 (<= 3 false positives of 30,000)

def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()

def auc(p, n):
    x = np.concatenate([p, n]); order = np.argsort(x, kind="mergesort"); ranks = np.empty(len(x))
    xs = x[order]; i = 0; r = np.empty(len(x))
    while i < len(x):
        j = i
        while j + 1 < len(x) and xs[j + 1] == xs[i]: j += 1
        r[i:j + 1] = (i + j) / 2 + 1; i = j + 1
    ranks[order] = r
    return float((ranks[:len(p)].sum() - len(p) * (len(p) + 1) / 2) / (len(p) * len(n)))

def sens_at_fp(p, n, max_fp):
    # largest-sensitivity strict-greater threshold with <= max_fp negatives above it
    ns = np.sort(n)[::-1]; th = ns[max_fp] if max_fp < len(ns) else -np.inf
    return float((p > th).mean()), float(th)

def choose_thresholds(P, N, max_fp=MAX_FP):
    best = None
    for td in np.arange(0, 15.01, 0.25):
        nd = N[:, 0] > td; pd = P[:, 0] > td
        for tb in np.arange(-5, 12.01, 0.25):
            fp = int((nd & (N[:, 1] > tb)).sum())
            if fp > max_fp: continue
            tp = int((pd & (P[:, 1] > tb)).sum())
            key = (tp, -fp, td, tb)
            if best is None or key > best[0]: best = (key, float(td), float(tb), tp, fp)
    return best

def main():
    f12p, f2p, out_model, out_rep = sys.argv[1:5]
    u12 = [s for _, s in read_fasta(f12p)]; u2 = [s for _, s in read_fasta(f2p)]
    f12 = folds(len(u12), K, SEED); f2 = folds(len(u2), K, SEED + 1)
    P = np.zeros((len(u12), 2)); N = np.zeros((len(u2), 2))
    for k in range(K):
        t12, t2 = set(f12[k]), set(f2[k])
        tr12 = [u12[i] for i in range(len(u12)) if i not in t12]; tr2 = [u2[i] for i in range(len(u2)) if i not in t2]
        dl, _, _ = train_donor(tr12, tr2); bg = background(tr2); bl = branch_llr_matrix(em_branch(tr12, bg), bg)
        for arr, idxs, src in ((P, f12[k], u12), (N, f2[k], u2)):
            for i in idxs:
                arr[i] = (donor_llr(dl, src[i][:DONOR_LEN]), branch_llr(bl, src[i]))
    term = None
    rep = {"seed": SEED, "folds": K, "n_u12": len(u12), "n_u2": len(u2), "max_fp": MAX_FP,
           "u12_sha256": sha(f12p), "u12_bytes": os.path.getsize(f12p), "u2_subset_sha256": sha(f2p), "u2_subset_bytes": os.path.getsize(f2p)}
    rep["auc"] = {"donor": auc(P[:, 0], N[:, 0]), "branch": auc(P[:, 1], N[:, 1]), "sum": auc(P.sum(1), N.sum(1))}
    for nm, j in (("donor", 0), ("branch", 1)):
        s, th = sens_at_fp(P[:, j], N[:, j], MAX_FP); s9, th9 = sens_at_fp(P[:, j], N[:, j], 30)
        rep[nm + "_alone"] = {"sens_at_fp3": s, "thr_fp3": th, "sens_at_fp30": s9, "thr_fp30": th9}
    key, td, tb, tp, fp = choose_thresholds(P, N)
    rep["rule"] = {"donor_bits": td, "branch_bits": tb, "tp": tp, "fp": fp, "sensitivity": tp / len(u12), "specificity": 1 - fp / len(u2)}
    # donor-only Youden J, for the record
    best = max(((float((P[:, 0] > t).mean() - (N[:, 0] > t).mean()), float(t)) for t in np.arange(-5, 20, 0.25)))
    rep["donor_youden"] = {"J": best[0], "thr": best[1]}
    # nested threshold transfer: thresholds chosen on the other 4 folds' out-of-fold scores, applied to the 5th
    tp_t = fp_t = 0
    for k in range(K):
        m12 = np.ones(len(u12), bool); m12[f12[k]] = False; m2 = np.ones(len(u2), bool); m2[f2[k]] = False
        _, d, b, _, _ = choose_thresholds(P[m12], N[m2], int(round(MAX_FP * (1 - 1 / K))))
        tp_t += int(((P[f12[k], 0] > d) & (P[f12[k], 1] > b)).sum()); fp_t += int(((N[f2[k], 0] > d) & (N[f2[k], 1] > b)).sum())
    rep["nested"] = {"sensitivity": tp_t / len(u12), "fp": fp_t, "specificity": 1 - fp_t / len(u2)}
    # subtype sensitivity and the compat rule (AU-AC / GU-AG)
    ends = [(s[:2], s[-2:]) for s in u12]
    called = (P[:, 0] > td) & (P[:, 1] > tb)
    compat = np.array([(a == "AT" and b == "AC") or (a == "GT" and b == "AG") for a, b in ends])
    rep["subtype"] = {"GT-AG": [int(called[[i for i, e in enumerate(ends) if e == ("GT", "AG")]].sum()), sum(e == ("GT", "AG") for e in ends)],
                      "AT-AC": [int(called[[i for i, e in enumerate(ends) if e == ("AT", "AC")]].sum()), sum(e == ("AT", "AC") for e in ends)],
                      "other_termini": [int(called[~compat].sum()), int((~compat).sum())],
                      "with_terminus_rule": int((called & compat).sum())}
    # final model: all U12, all U2 of the subset
    dl, f12m, f2m = train_donor(u12, u2); bg = background(u2); pwm = em_branch(u12, bg)
    with open(out_model, "w") as f:
        f.write("# Seqeron U12-vs-U2 typing model (generated by docs/Evidence/SPLICE-PREDICT-001/u12_train.py; do not edit)\n")
        f.write("# Trained on IAOD GRCh38 U12 (681 introns) and a fixed-seed subset of U2 introns; CC-BY, see u12_typing_model.LICENSE.md\n")
        f.write("# Frequencies are add-%.1f smoothed; columns A C G T; rows = intron position 1..12 (donor) / motif position 1..9 (branch)\n" % PSEUDO)
        for name, mat in (("donor_u12", f12m), ("donor_u2", f2m), ("branch_u12", pwm), ("branch_bg", [bg])):
            f.write("@%s %d\n" % (name, len(mat)))
            for row in mat: f.write("\t".join(repr(x) for x in row) + "\n")
        f.write("@thresholds 2\ndonor_bits\t%r\nbranch_bits\t%r\n" % (td, tb))
    rep["final_consensus"] = "".join(ALPHA[max(range(4), key=lambda i: pwm[k][i])] for k in range(BR_W))
    json.dump(rep, open(out_rep, "w"), indent=1, sort_keys=True)
    print(json.dumps(rep, indent=1, sort_keys=True))

if __name__ == "__main__": main()
