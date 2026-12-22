"""Gene-set comparison of two metagenomic predictors against RefSeq CDS on held-out contigs (B11 F67).

usage: python3 -I meta_compare.py truth.tsv manifest.tsv NAME1=pred1 NAME2=pred2 ... [exclude=ORGANISM_SUBSTRING ...] OUT.json
  pred files: either Prodigal `-f gbk` output (name ends .gbk) or a TSV  contig, start, end, strand, left_partial, right_partial
              (1-based inclusive forward coordinates; partial flags 0/1).
Matching (stop = the 3' end of the gene on its strand, start = the 5' end):
  stop-match  : same contig, strand and stop coordinate;
  exact       : stop-match and the same start coordinate.
Evaluated genes: predictions that are complete at both ends (partial predictions at a contig edge are ignored, as the truncated annotated
genes are not in the truth set) against annotated CDS lying completely inside the contig. precision = matched predictions / predictions,
recall = matched truth / truth, F1 = harmonic mean; micro-averaged over all contigs, per contig length class, per genome.
"""
import sys, re, json, collections


def read_truth(p):
    t = collections.defaultdict(set)
    for i, l in enumerate(open(p)):
        if i == 0: continue
        c, a, b, s = l.rstrip("\n").split("\t"); t[c].add((int(a), int(b), s))
    return t


def read_pred(p):
    pr = collections.defaultdict(list); seqs = []
    if p.endswith(".gbk"):
        cur = None
        for l in open(p):
            if l.startswith("DEFINITION"):
                cur = re.search(r'seqhdr="([^"]+)"', l).group(1); seqs.append(cur)
            m = re.match(r"\s+CDS\s+(complement\()?(<?)(\d+)\.\.(>?)(\d+)\)?", l)
            if m:
                comp, lp, a, rp, b = m.groups()
                pr[cur].append((int(a), int(b), "-" if comp else "+", 1 if lp else 0, 1 if rp else 0))
    else:
        for i, l in enumerate(open(p)):
            if i == 0 and l.startswith("contig"): continue
            f = l.rstrip("\n").split("\t")
            pr[f[0]].append((int(f[1]), int(f[2]), f[3], int(f[4]), int(f[5])))
    return pr


def f1(tp_p, n_p, tp_t, n_t):
    P = tp_p / n_p if n_p else 0.0; R = tp_t / n_t if n_t else 0.0
    return {"precision": P, "recall": R, "f1": 2 * P * R / (P + R) if P + R else 0.0, "n_pred": n_p, "n_truth": n_t, "tp_pred": tp_p, "tp_truth": tp_t}


def evaluate(truth, pred, contigs):
    acc = {"stop": [0, 0, 0, 0], "exact": [0, 0, 0, 0]}
    for c in contigs:
        T = truth.get(c, set())
        P = [(a, b, s) for a, b, s, lp, rp in pred.get(c, []) if not lp and not rp]
        tstop = {(s, a if s == "-" else b): (a, b) for a, b, s in T}
        pstop = {(s, a if s == "-" else b) for a, b, s in P}
        for kind in ("stop", "exact"):
            tpp = 0
            for a, b, s in P:
                key = (s, a if s == "-" else b)
                if key in tstop and (kind == "stop" or tstop[key] == (a, b)): tpp += 1
            tpt = 0
            pset = {(s, a if s == "-" else b): (a, b) for a, b, s in P}
            for a, b, s in T:
                key = (s, a if s == "-" else b)
                if key in pset and (kind == "stop" or pset[key] == (a, b)): tpt += 1
            r = acc[kind]; r[0] += tpp; r[1] += len(P); r[2] += tpt; r[3] += len(T)
    return {k: f1(*v) for k, v in acc.items()}


def main():
    truth = read_truth(sys.argv[1])
    man = [l.rstrip("\n").split("\t") for l in open(sys.argv[2])][1:]
    cls = {m[0]: int(m[6]) for m in man}; gen = {m[0]: m[2] + " " + m[1] for m in man}
    preds = {}; excl = []
    for a in sys.argv[3:-1]:
        n, p = a.split("=", 1)
        if n == "exclude": excl.append(p)
        else: preds[n] = read_pred(p)
    out = {}
    allc = list(cls)
    for n, p in preds.items():
        out[n] = {"all": evaluate(truth, p, allc)}
        for L in sorted(set(cls.values())):
            out[n]["len_%d" % L] = evaluate(truth, p, [c for c in allc if cls[c] == L])
        if excl:
            keep = [c for c in allc if not any(x in gen[c] for x in excl)]
            out[n]["all_excluding"] = {"excluded": excl, **evaluate(truth, p, keep)}
        out[n]["genome"] = {g: evaluate(truth, p, [c for c in allc if gen[c] == g]) for g in sorted(set(gen.values()))}
    json.dump(out, open(sys.argv[-1], "w"), indent=1, sort_keys=True)
    for n in preds:
        a = out[n]["all"]
        if excl:
            e = out[n]["all_excluding"]; print("%-12s excluding %s: stop F1 %.4f exact F1 %.4f" % (n, excl, e["stop"]["f1"], e["exact"]["f1"]))
        print("%-12s stop F1 %.4f (P %.4f R %.4f)  exact F1 %.4f (P %.4f R %.4f)  preds %d truth %d" % (n, a["stop"]["f1"], a["stop"]["precision"], a["stop"]["recall"], a["exact"]["f1"], a["exact"]["precision"], a["exact"]["recall"], a["stop"]["n_pred"], a["stop"]["n_truth"]))


main()
