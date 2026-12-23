#!/usr/bin/env python3
"""Compare RepeatMasker (RMBlast engine, user-supplied library) with Seqeron's RepeatLibraryAnnotator.

Seqeron-review/1.0 harness for ANNOT-REPEATLIB-001 (B11 F73). Standard library only (Python >= 3.8).

Inputs
  --lib      Dfam-RepeatMasker.lib (or any RepeatMasker-style FASTA library, headers ">name#class/family ...")
  --fasta    query FASTA                              (or)  --planted-seed N  to generate the F69 planted-copy benchmark
  --workdir  output directory

Engines (both are run unless a pre-computed result is given)
  --rm       path to the RepeatMasker script          [default: RepeatMasker on PATH]
  --rm-out   an existing RepeatMasker *.out table (skips running RepeatMasker)
  --species  NAME: run RepeatMasker with -species NAME (FamDB, no -lib; RepeatMasker refuses the two together) and compare it with Seqeron
             run on --lib. The two tools then use DIFFERENT family sets (FamDB species-limited set vs the whole --lib), so
             family-level differences are expected; the report says so. FamDB partitions: tools/repeatmasker-oracle/run.sh fetch-dfam.
  --driver   path to repeatlib_driver.dll (see docs/Evidence/ANNOT-REPEATLIB-001/repeatlib_driver);
             [default: built from that project with `dotnet build -c Release`]
  --seqeron-tsv an existing driver TSV (skips running the driver)

Output: a table on stdout and <workdir>/comparison.json.
Metrics RM vs Seqeron (always): base-level agreement, hit-level agreement, boundary error, class/family and name agreement.
With a truth set (planted benchmark): recall / base precision / boundary error / label agreement of each engine vs truth.
"""
import argparse, collections, json, os, random, shutil, statistics, subprocess, sys, time

COMP = str.maketrans("ACGTN", "TGCAN")
rc = lambda s: s.translate(COMP)[::-1]


def read_lib(path):
    fam = []; name = label = None; parts = []
    with open(path) as fh:
        for line in fh:
            if line[0] == ">":
                if name: fam.append((name, label, "".join(parts)))
                h = line[1:].split()[0]; name, _, label = h.partition("#"); parts = []
            else:
                parts.append(line.strip().upper())
    if name: fam.append((name, label, "".join(parts)))
    return fam


def planted(lib_path, work, seed):
    """Identical RNG order to docs/Evidence/ANNOT-REPEATLIB-001/repeatlib_compare.py (same seeds -> same query)."""
    rnd = random.Random(seed)
    fam = read_lib(lib_path)
    usable = [f for f in fam if 250 <= len(f[2]) <= 6000 and set(f[2]) <= set("ACGT")]
    chosen = rnd.sample(usable, 45)

    def mutate(s, d):
        out = []; i = 0
        while i < len(s):
            r = rnd.random()
            if r < d / 8 / 2:
                i += rnd.randint(1, 3); continue
            if r < d / 8:
                out.append("".join(rnd.choice("ACGT") for _ in range(rnd.randint(1, 3))))
            if rnd.random() < d:
                b = s[i]; ts = {"A": "G", "G": "A", "C": "T", "T": "C"}[b]
                out.append(ts if rnd.random() < 2 / 3 else rnd.choice([x for x in "ACGT" if x not in (b, ts)]))
            else:
                out.append(s[i])
            i += 1
        return "".join(out)

    def background(n):
        return "".join(rnd.choices("ACGT", weights=[29.5, 20.5, 20.5, 29.5], k=n))

    truth = []; seq = []; pos = 0
    divs = [0.05, 0.10, 0.15, 0.20, 0.25, 0.30]
    jobs = [(f, d) for f in chosen for d in rnd.sample(divs, 2)]
    rnd.shuffle(jobs)
    for f, d in jobs:
        gap = background(rnd.randint(300, 1500)); seq.append(gap); pos += len(gap)
        cons = f[2]; L = rnd.randint(150, min(len(cons), 1200)); st = rnd.randint(0, len(cons) - L)
        mut = mutate(cons[st:st + L], d); strand = rnd.choice("+-")
        ins = mut if strand == "+" else rc(mut)
        truth.append(dict(name=f[0], label=f[1], start=pos, end=pos + len(ins), strand=strand, div=d))
        seq.append(ins); pos += len(ins)
    seq.append(background(500))
    q = "".join(seq)
    fa = os.path.join(work, "planted.fa")
    with open(fa, "w") as o: o.write(">planted\n" + q + "\n")
    json.dump(truth, open(os.path.join(work, "truth.json"), "w"))
    return fa, truth, len(q)


def run_rm(rm, fa, lib, work, engine, threads, extra, low=False, species=None):
    d = os.path.join(work, "rm"); os.makedirs(d, exist_ok=True)
    src = ["-species", species] if species else ["-lib", os.path.abspath(lib)]   # RepeatMasker: -lib and -species are mutually exclusive
    cmd = [rm, "-engine", engine] + src + ["-pa", str(threads)] + ([] if low else ["-nolow"]) + ["-no_is", "-dir", d] + extra + [os.path.abspath(fa)]
    t = time.time(); subprocess.run(cmd, check=True); dt = time.time() - t
    out = os.path.join(d, os.path.basename(fa) + ".out")
    return out, dt


def parse_rm_out(path):
    """RepeatMasker .out: score div del ins query qbeg qend (qleft) [C|+] repeat class rbeg rend rleft id."""
    hits = []
    for line in open(path):
        f = line.split()
        if len(f) < 14 or not f[0].isdigit():
            continue
        strand = "-" if f[8] == "C" else "+"
        hits.append(dict(name=f[9], label=f[10], start=int(f[5]) - 1, end=int(f[6]), strand=strand, score=int(f[0]), ident=100 - float(f[1])))
    return hits


def parse_seqeron(path):
    hits = []
    for l in open(path):
        f = l.rstrip("\n").split("\t")
        hits.append(dict(name=f[0], label=f[1], start=int(f[2]), end=int(f[3]), strand=f[4], score=int(f[5]), ident=float(f[6])))
    return hits


def run_driver(driver, lib, fa, work):
    out = os.path.join(work, "hits_seqeron.tsv")
    if driver is None:
        proj = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "docs", "Evidence", "ANNOT-REPEATLIB-001", "repeatlib_driver")
        subprocess.run(["dotnet", "build", "-c", "Release", os.path.abspath(proj)], check=True, stdout=subprocess.DEVNULL)
        driver = os.path.join(os.path.abspath(proj), "bin", "Release", "net10.0", "repeatlib_driver.dll")
        if not os.path.exists(driver):
            cand = [os.path.join(r, f) for r, _, fs in os.walk(os.path.join(os.path.abspath(proj), "bin", "Release")) for f in fs if f == "repeatlib_driver.dll"]
            driver = cand[0]
    t = time.time(); subprocess.run(["dotnet", driver, lib, fa, out], check=True, stderr=subprocess.DEVNULL); return out, time.time() - t


def union(iv):
    iv = sorted(iv); res = []
    for s, e in iv:
        if res and s <= res[-1][1]: res[-1][1] = max(res[-1][1], e)
        else: res.append([s, e])
    return res


def covered(a0, a1, hits):
    return sum(max(0, min(a1, e) - max(a0, s)) for s, e in union([(h["start"], h["end"]) for h in hits]))


def base_cmp(ref, test):
    """base-level: reference mask vs test mask."""
    u1 = union([(h["start"], h["end"]) for h in ref]); u2 = union([(h["start"], h["end"]) for h in test])
    n1 = sum(e - s for s, e in u1); n2 = sum(e - s for s, e in u2)
    i = j = inter = 0
    while i < len(u1) and j < len(u2):
        lo = max(u1[i][0], u2[j][0]); hi = min(u1[i][1], u2[j][1])
        if hi > lo: inter += hi - lo
        if u1[i][1] < u2[j][1]: i += 1
        else: j += 1
    return dict(ref_bp=n1, test_bp=n2, inter_bp=inter, test_precision=round(inter / n2, 4) if n2 else None,
                test_recall=round(inter / n1, 4) if n1 else None, jaccard=round(inter / (n1 + n2 - inter), 4) if n1 + n2 - inter else None)


def hit_cmp(ref, test, frac=0.5):
    """For each reference hit, the test hit with the largest overlap; matched when overlap >= frac of the ref hit."""
    matched = 0; ds = []; de = []; lab = nm = strand = 0
    for r in ref:
        ov = [(min(h["end"], r["end"]) - max(h["start"], r["start"]), h) for h in test if h["end"] > r["start"] and h["start"] < r["end"]]
        if not ov: continue
        o, h = max(ov, key=lambda x: x[0])
        if o >= frac * (r["end"] - r["start"]):
            matched += 1; ds.append(abs(h["start"] - r["start"])); de.append(abs(h["end"] - r["end"]))
            lab += h["label"] == r["label"]; nm += h["name"] == r["name"]; strand += h["strand"] == r["strand"]
    pct = lambda xs, p: sorted(xs)[min(len(xs) - 1, int(p * len(xs)))] if xs else None
    return dict(ref_hits=len(ref), matched=matched, label_agree=f"{lab}/{matched}", name_agree=f"{nm}/{matched}", strand_agree=f"{strand}/{matched}",
                median_abs_start_err=statistics.median(ds) if ds else None, median_abs_end_err=statistics.median(de) if de else None,
                p90_abs_start_err=pct(ds, .9), p90_abs_end_err=pct(de, .9))


def best_by_segment(hits, cuts):
    """For every segment [cuts[i], cuts[i+1]) the best-scoring hit covering it (or None). Sweep with a heap."""
    import heapq
    hs = sorted(range(len(hits)), key=lambda i: hits[i]["start"]); out = []; heap = []; k = 0
    for i in range(len(cuts) - 1):
        a = cuts[i]
        while k < len(hs) and hits[hs[k]]["start"] <= a:
            heapq.heappush(heap, (-hits[hs[k]]["score"], hs[k])); k += 1
        while heap and hits[heap[0][1]]["end"] <= a: heapq.heappop(heap)
        out.append(hits[heap[0][1]] if heap else None)
    return out


def base_label_cmp(ref, test):
    """Per base covered by BOTH engines: do the best-scoring hits of each engine carry the same class/family label / top-level class / name?"""
    cuts = sorted({x for h in ref + test for x in (h["start"], h["end"])})
    br = best_by_segment(ref, cuts); bt = best_by_segment(test, cuts)
    tot = fam = cls = nm = 0
    for i in range(len(cuts) - 1):
        if br[i] is None or bt[i] is None: continue
        n = cuts[i + 1] - cuts[i]; tot += n
        fam += n * (br[i]["label"] == bt[i]["label"]); cls += n * (br[i]["label"].split("/")[0] == bt[i]["label"].split("/")[0]); nm += n * (br[i]["name"] == bt[i]["name"])
    f = lambda x: round(x / tot, 4) if tot else None
    return dict(shared_bp=tot, class_family_label_agree=f(fam), top_level_class_agree=f(cls), family_name_agree=f(nm))


def truth_eval(hits, truth):
    rec = 0; ds = []; de = []; lab = nm = 0; per = collections.defaultdict(lambda: [0, 0])
    tiv = [dict(start=t["start"], end=t["end"]) for t in truth]
    for t in truth:
        span = t["end"] - t["start"]
        ov = [h for h in hits if h["end"] > t["start"] and h["start"] < t["end"]]
        per[t["div"]][1] += 1
        if covered(t["start"], t["end"], ov) >= 0.5 * span:
            rec += 1; per[t["div"]][0] += 1
            b = max(ov, key=lambda h: min(h["end"], t["end"]) - max(h["start"], t["start"]))
            ds.append(abs(b["start"] - t["start"])); de.append(abs(b["end"] - t["end"]))
            top = max(ov, key=lambda h: h["score"]); lab += top["label"] == t["label"]; nm += top["name"] == t["name"]
    total = sum(h["end"] - h["start"] for h in hits)
    inside = sum(covered(h["start"], h["end"], tiv) for h in hits)
    outside = sum(1 for h in hits if covered(h["start"], h["end"], tiv) < 0.5 * (h["end"] - h["start"]))
    return dict(hits=len(hits), recall=f"{rec}/{len(truth)}", recall_by_div={f"{k:.2f}": f"{v[0]}/{v[1]}" for k, v in sorted(per.items())},
                best_hit_label_correct=f"{lab}/{rec}", best_hit_name_correct=f"{nm}/{rec}",
                base_precision=round(inside / total, 4) if total else None, hits_outside_truth=outside,
                median_abs_start_err=statistics.median(ds) if ds else None, median_abs_end_err=statistics.median(de) if de else None)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--lib", required=True); ap.add_argument("--workdir", required=True)
    ap.add_argument("--fasta"); ap.add_argument("--planted-seed", type=int)
    ap.add_argument("--rm", default=shutil.which("RepeatMasker") or "RepeatMasker"); ap.add_argument("--rm-out")
    ap.add_argument("--engine", default="rmblast"); ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--rm-extra", default="", help="extra RepeatMasker arguments, e.g. '-s' or '-cutoff 225'")
    ap.add_argument("--low", action="store_true", help="do not pass -nolow: RepeatMasker also masks simple repeats / low complexity (Seqeron does not annotate them)")
    ap.add_argument("--species", help="RepeatMasker -species NAME (FamDB) instead of -lib; Seqeron still uses --lib (different family sets, see above)")
    ap.add_argument("--driver"); ap.add_argument("--seqeron-tsv")
    a = ap.parse_args()
    os.makedirs(a.workdir, exist_ok=True)
    truth = None
    if a.planted_seed is not None:
        fa, truth, n = planted(a.lib, a.workdir, a.planted_seed)
    elif a.fasta:
        fa = a.fasta
        tj = os.path.join(a.workdir, "truth.json")
        truth = json.load(open(tj)) if os.path.exists(tj) else None
    else:
        ap.error("need --fasta or --planted-seed")
    secs = {}
    if a.rm_out: rmo = a.rm_out
    else: rmo, secs["repeatmasker"] = run_rm(a.rm, fa, a.lib, a.workdir, a.engine, a.threads, a.rm_extra.split(), a.low, a.species)
    if a.seqeron_tsv: sq = a.seqeron_tsv
    else: sq, secs["seqeron"] = run_driver(a.driver, a.lib, fa, a.workdir)
    rm_hits = parse_rm_out(rmo); sq_hits = parse_seqeron(sq)
    res = {}
    if a.species:
        lib_names = {f[0] for f in read_lib(a.lib)}; rm_names = {h["name"] for h in rm_hits}
        res["family_sets_note"] = (
            f"DIFFERENT FAMILY SETS: RepeatMasker ran with -species {a.species} (the FamDB families of that taxon and its ancestors, from the installed Dfam release), "
            f"Seqeron ran with {os.path.basename(a.lib)} ({len(lib_names)} consensi, all taxa). Differences in recall, precision, family names and class labels "
            "therefore mix the algorithm difference with the family-set difference; family-level differences are expected. RepeatMasker is the reference tool, not ground truth.")
        res["family_sets"] = dict(repeatmasker_species=a.species, seqeron_library=os.path.basename(a.lib), library_consensi=len(lib_names),
                                  distinct_names_in_rm_hits=len(rm_names), rm_hit_names_present_in_library=len(rm_names & lib_names))
    res.update(repeatmasker_out=rmo, seqeron_tsv=sq, seconds={k: round(v, 1) for k, v in secs.items()},
               hits=dict(repeatmasker=len(rm_hits), seqeron=len(sq_hits)),
               base_level_repeatmasker_as_reference=base_cmp(rm_hits, sq_hits),
               base_label_agreement_best_hit_per_base=base_label_cmp(rm_hits, sq_hits),
               hit_level_repeatmasker_as_reference=hit_cmp(rm_hits, sq_hits),
               hit_level_seqeron_as_reference=hit_cmp(sq_hits, rm_hits))
    if truth:
        res["vs_truth"] = dict(repeatmasker=truth_eval(rm_hits, truth), seqeron=truth_eval(sq_hits, truth))
    json.dump(res, open(os.path.join(a.workdir, "comparison.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))
    if a.species: print("\nNOTE: " + res["family_sets_note"], file=sys.stderr)


if __name__ == "__main__":
    sys.exit(main())
