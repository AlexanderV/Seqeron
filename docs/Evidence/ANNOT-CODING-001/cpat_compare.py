"""Held-out comparison of the Seqeron built-in CPAT model with CPAT 3.0.5 (oracle only).

usage: python3 -I cpat_compare.py test_coding_mrna.fa test_noncoding.fa CPAT_ORF_prob.best.tsv OURS.tsv OUR_CUTOFF OUT.json [CPAT_CUTOFF=0.364]
  CPAT_ORF_prob.best.tsv : `cpat -g test.fa -d Human_logitModel.RData -x Human_Hexamer.tsv` output (oracle, run, not copied)
  OURS.tsv               : `cpat_driver score` output (id, best-ORF probability or NA, ORF length)
Transcripts without an ORF longer than 75 nt (no row in either tool) get probability 0 in both (called non-coding).
"""
import sys, json
import numpy as np
from scipy.stats import rankdata, spearmanr, pearsonr


def ids(path):
    return [l[1:].split()[0].upper() for l in open(path) if l.startswith(">")]   # CPAT upper-cases sequence ids (FBtr -> FBTR)


def auc(y, p):
    r = rankdata(p); n1 = int(y.sum()); n0 = len(y) - n1
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def main():
    cod_f, non_f, cpat_f, ours_f, our_cut, out = sys.argv[1:7]
    cpat_cut = float(sys.argv[7]) if len(sys.argv) > 7 else 0.364
    our_cut = float(our_cut)
    coding, noncoding = ids(cod_f), ids(non_f)
    order = coding + noncoding
    y = np.array([1] * len(coding) + [0] * len(noncoding))
    cp, ou = {}, {}
    for i, l in enumerate(open(cpat_f)):
        if i == 0: continue
        f = l.rstrip("\n").split("\t"); cp[f[0].upper()] = float(f[10])
    for l in open(ours_f):
        f = l.rstrip("\n").split("\t")
        if f[1] != "NA": ou[f[0].upper()] = float(f[1])
    pc = np.array([cp.get(k, 0.0) for k in order]); po = np.array([ou.get(k, 0.0) for k in order])
    both = np.array([(k in cp) and (k in ou) for k in order])
    res = {"n_coding": len(coding), "n_noncoding": len(noncoding), "no_orf_cpat": int(sum(k not in cp for k in order)),
           "no_orf_ours": int(sum(k not in ou for k in order)), "orf_in_one_tool_only": int(sum((k in cp) != (k in ou) for k in order))}
    res["auc_cpat"], res["auc_ours"] = auc(y, pc), auc(y, po)
    res["auc_diff_ours_minus_cpat"] = res["auc_ours"] - res["auc_cpat"]
    rng = np.random.default_rng(20261221); diffs = []
    for _ in range(2000):
        s = rng.integers(0, len(y), len(y))
        if y[s].min() == y[s].max(): continue
        diffs.append(auc(y[s], po[s]) - auc(y[s], pc[s]))
    res["auc_diff_bootstrap_95ci"] = [float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))]
    res["pearson_probability"] = float(pearsonr(pc[both], po[both])[0]); res["spearman_probability"] = float(spearmanr(pc[both], po[both])[0])
    res["n_both"] = int(both.sum())
    cc, oc = pc >= cpat_cut, po >= our_cut
    res["cpat_cutoff"], res["our_cutoff"] = cpat_cut, our_cut
    res["call_agreement_each_own_cutoff"] = float((cc == oc).mean())
    oc_same = po >= cpat_cut
    res["call_agreement_both_at_cpat_cutoff"] = float((cc == oc_same).mean())
    for nm, c in (("cpat", cc), ("ours", oc), ("ours_at_cpat_cutoff", oc_same)):
        se = float(c[y == 1].mean()); sp = float((~c[y == 0]).mean())
        res["sens_" + nm], res["spec_" + nm], res["acc_" + nm] = se, sp, float((c == (y == 1)).mean())
    # cutoff at which our held-out Se == Sp (diagnostic only; the shipped cutoff is derived from training data)
    best = min(np.unique(po), key=lambda c: abs((po[y == 1] >= c).mean() - (po[y == 0] < c).mean()))
    res["our_heldout_tgroc_cutoff_diagnostic"] = float(best)
    json.dump(res, open(out, "w"), indent=1, sort_keys=True); print(json.dumps(res, indent=1, sort_keys=True))


main()
