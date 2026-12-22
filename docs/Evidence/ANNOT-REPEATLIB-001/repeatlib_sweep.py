#!/usr/bin/env python3
"""Parameter sweep on an existing repeatlib_compare.py workdir (planted.fa + truth.json).
Usage: repeatlib_sweep.py <Dfam-RepeatMasker.lib> <workdir> <driver.dll> "<k,minSeedHits,margin|noprune>" ...
Prints recall (>=50% of the planted span covered), label/name agreement of the best hit, base precision and seconds."""
import json, os, subprocess, sys, time
lib, work, driver = sys.argv[1:4]
truth = json.load(open(f"{work}/truth.json"))
def cover(a0, a1, hits):
    iv = sorted((max(a0, s), min(a1, e)) for s, e in hits if e > a0 and s < a1)
    tot = 0; cur = None
    for s, e in iv:
        if cur is None: cur = [s, e]
        elif s <= cur[1]: cur[1] = max(cur[1], e)
        else: tot += cur[1] - cur[0]; cur = [s, e]
    return tot + (cur[1] - cur[0] if cur else 0)
for spec in sys.argv[4:]:
    k, m, g = spec.split(",")
    env = dict(os.environ)
    if g == "noprune": env["NO_PRUNE"] = "1"
    else: env["MARGIN"] = g
    out = f"{work}/sweep_{k}_{m}_{g}.tsv"; t = time.time()
    subprocess.run(["dotnet", driver, lib, f"{work}/planted.fa", out, "225", k, m], check=True, env=env, stderr=subprocess.DEVNULL)
    dt = time.time() - t
    hits = [l.rstrip("\n").split("\t") for l in open(out)]
    iv = [(int(h[2]), int(h[3])) for h in hits]
    rec = 0; name_ok = 0; label_ok = 0; by = {}
    for t_ in truth:
        ov = [h for h in hits if int(h[3]) > t_["start"] and int(h[2]) < t_["end"]]
        ok = cover(t_["start"], t_["end"], [(int(h[2]), int(h[3])) for h in ov]) >= 0.5 * (t_["end"] - t_["start"])
        by.setdefault(t_["div"], [0, 0])[1] += 1
        if ok:
            rec += 1; by[t_["div"]][0] += 1
            best = max(ov, key=lambda h: int(h[5]))
            name_ok += best[0] == t_["name"]; label_ok += best[1] == t_["label"]
    tr = [(t_["start"], t_["end"]) for t_ in truth]
    tot = sum(e - s for s, e in iv); inn = sum(cover(s, e, tr) for s, e in iv)
    print(f"k={k} minSeeds={m} {g}: recall {rec}/{len(truth)} (by div {', '.join(f'{d:.2f}:{v[0]}/{v[1]}' for d, v in sorted(by.items()))}); best-hit name {name_ok}/{rec}, label {label_ok}/{rec}; base precision {inn/tot if tot else 0:.4f}; hits {len(hits)}; {dt:.1f}s")
