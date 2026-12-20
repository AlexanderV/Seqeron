#!/usr/bin/env python3
"""B09 WP114e (audit R15-14d) oracle of the OTHER branches and options of the PRSS procedure of the FASTA package: the installed `ssearch36` 36.3.8i (see generate_prss_oracle.py for the recipe: `-T 1`, libfaketime with a frozen
clock WITH a fractional second, the microsecond reading measured by a probe, every row run TWICE and compared byte for byte after masking the CPU-time fields, valgrind on a sample, on every row that differs or fails and on every row that uses the Altschul/Gish parameters).
Sets (field `set`):
  n   the unscaled-normal statistics (`proc_hist_n`): `-z 0` on libraries of 3..300 residues, `-z 1 / 4 / 5` on libraries below 10 residues or with a narrow shuffled-score range, repeats (no score below the high-score threshold);
  a   the Altschul/Gish parameters (`proc_hist_a`): `-k 1 .. 9` (fewer than 10 scores), `-z 3`, and shuffled scores without variance (one-residue sequences), every matrix and gap pair the program has parameters for, plus gap pairs it has none for
      (the program then scores with uninitialised memory: valgrind proof, recorded as refused);
  k   `-k` above 1000 (1001 .. 60000: the order in which the result buffers are saved follows the buffer ring) and `-k` 10 .. 20;
  z   `-z 1 .. 5` with the local shuffle window `-v` (0 or 3 .. 60).
Output: one JSON object per line, gzip: set, id, kind, query, library, k, matrix, gapopen, gapext, zflag, window, usec (measured), usec_requested, branch (`mle`, `unscaled`, `ag` or `refused`), stats_line, score_line (the alignment header, absent when the score is 0 or the hit is not listed), list_line (the line of the hit list), score, zscore, bits, evalue, valgrind.
The generator writes only into its own work directory; it REFUSES an output path that is absolute, starts with `~` or has a `..` component.
Usage: python3 scripts/alignment/generate_prss_oracle_options.py OUT.jsonl.gz [rows_per_set=320] [seed=20261217]   (needs ssearch36, libfaketime, valgrind)"""
import gzip
import json
import os
import random
import re
import subprocess
import sys
import tempfile
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import generate_prss_oracle as base  # noqa: E402

AA = base.AA
VALGRIND_EVERY = 25


def parse(out):
    stats = re.search(r"^Statistics: .*$", out, re.M)
    sline = re.search(r"^ s-w opt: .*$", out, re.M)
    best = re.search(r"^The best scores are:.*\n(.*)$", out, re.M)
    d = {"stats_line": stats.group(0) if stats else None, "score_line": sline.group(0) if sline else None, "list_line": best.group(1) if best else None, "branch": "refused"}
    if stats:
        t = stats.group(0)
        d["branch"] = "mle" if "MLE statistics" in t else "unscaled" if "Unscaled statistics" in t else "ag" if "Altschul/Gish" in t else "refused"
    if sline:
        m = re.search(r"s-w opt:\s+(-?\d+)\s+Z-score:\s+(\S+)\s+bits:\s+(\S+)\s+E\(1\):\s+(\S+)", sline.group(0))
        if m:
            d.update(score=int(m.group(1)), zscore=m.group(2), bits=m.group(3), evalue=m.group(4))
    return d


def make_set_rows(name, n, r):
    rows = []
    for i in range(n):
        gap = None
        if name == "n":
            kind = r.choice(["tiny", "tiny", "unrelated", "related", "skewed", "repeat", "short"])
            if kind == "short":
                q, lib = base.rand(r, r.randint(10, 80)), base.rand(r, r.randint(10, 14))
            else:
                q, lib = base.make_pair(r, kind)
            z = r.choice([0, 0, 0, 1, 4, 5]) if kind in ("tiny", "repeat", "short") else 0
            k, win = r.choice([500, 500, 100, 250, 1000, 84, 83, 85, 200, 101, 333, 10, 11, 20, 50]), 0
        elif name == "a":
            kind = r.choice(["tiny", "unrelated", "related", "const", "const", "skewed"])
            if kind == "const":
                c = r.choice(AA)
                q, lib = c * r.randint(10, 40), c * r.randint(10, 60)
                z, k, win = r.choice([0, 1, 2, 4, 5]), r.choice([500, 100, 250, 12, 10]), 0
            else:
                q, lib = base.make_pair(r, kind)
                z, k, win = r.choice([3, 3, 1, 0, 2]), r.choice([1, 2, 3, 5, 7, 8, 9, 500, 100]), 0
                if z != 3 and k >= 10:
                    k = r.choice([1, 2, 3, 4, 5, 6, 7, 8, 9])
        elif name == "k":
            kind = r.choice(["related", "unrelated", "skewed", "related"])
            q, lib = base.make_pair(r, kind)
            q, lib = q[:50], lib[:70]
            z, win = 1, 0
            k = r.choice([int(10 ** r.uniform(3.0, 4.0)) for _ in range(6)] + [r.randint(1001, 1300)] * 3 + [r.randint(10, 20)] * 2 + [r.randint(30000, 60000)])
        else:
            kind = r.choice(["related", "unrelated", "skewed", "repeat", "tiny"])
            q, lib = base.make_pair(r, kind)
            z = r.choice([1, 2, 4, 5, 1])
            win = r.choice([0, 0, 3, 5, 8, 10, 15, 20, 30, 60])
            k = r.choice([500, 100, 250, 1000, 333, 51])
        matrix = r.choice(base.MATRICES)
        gopen, gext = r.choice(base.GAPS.get(matrix, base.DEFAULT_GAPS))
        if name == "a":
            pick = r.random()
            if pick < 0.12:    # small gap pairs: most of the cells the program has no parameters for (it then scores with uninitialised memory)
                gopen, gext = r.randint(0, 12), r.randint(0, 4)
            elif pick < 0.45:  # the measured grid
                gopen, gext = r.randint(0, 40), r.randint(0, 20)
            elif pick < 0.6:   # beyond the grid: the program answers like the edge
                gopen, gext = r.randint(41, 80), r.randint(0, 30)
        rows.append({"set": name, "id": i, "kind": kind, "query": q, "library": lib, "k": k, "matrix": matrix, "gapopen": gopen, "gapext": gext, "zflag": z, "window": win, "usec_requested": r.randint(0, 999999)})
    return rows


def run_row(args):
    row, work, serial = args
    base_env = {"PATH": "/usr/bin:/bin", "LC_ALL": "C", "LD_PRELOAD": base.FAKETIME_LIB}
    usec = row["usec_requested"]
    qf, lf = os.path.join(work, "q%d.fa" % serial), os.path.join(work, "l%d.fa" % serial)
    open(qf, "w").write(">q\n" + row["query"] + "\n")
    open(lf, "w").write(">l\n" + row["library"] + "\n")
    env = dict(base_env, FAKETIME="2026-01-01 00:00:00.%06d" % usec)
    seen = base.seen_usec(env)
    cmd = ["/usr/bin/ssearch36", "-T", "1", "-q", "-k", str(row["k"]), "-s", row["matrix"], "-f", "-%d" % row["gapopen"], "-g", "-%d" % row["gapext"], "-z", str(row["zflag"])]
    if row["window"]:
        cmd += ["-v", str(row["window"])]
    cmd += [qf, lf]
    a, b = base.run(cmd, env), base.run(cmd, env)
    out = dict(row, usec=seen, valgrind=None)
    ok = a.returncode == 0 and a.stdout == b.stdout and "\nStatistics: " in a.stdout
    sample = serial % VALGRIND_EVERY == 0
    # every row that uses the Altschul/Gish parameters is classified by valgrind: an undefined cell does not always print zeros (the uninitialised memory can hold any number, the same one in both runs)
    if not ok or sample or "Altschul/Gish" in a.stdout:
        vg = base.run(["valgrind", "--error-exitcode=99", "-q"] + cmd, env)
        out["valgrind"] = "clean" if vg.returncode == 0 and vg.stdout == a.stdout else "exit %d: %s" % (vg.returncode, (vg.stderr.strip().splitlines() or [""])[0][:160])
    if ok and (out["valgrind"] in (None, "clean")):
        out.update(parse(a.stdout))
    else:
        out.update(branch="refused", status=a.returncode)
    for x in (qf, lf):
        os.remove(x)
    return out


def main():
    out_path = sys.argv[1]
    if os.path.isabs(out_path) or out_path.startswith("~") or ".." in out_path.replace("\\", "/").split("/"):
        sys.exit("refused: the output path must be relative, without '..' and without '~'")
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 320
    r = random.Random(int(sys.argv[3]) if len(sys.argv) > 3 else 20261217)
    work = tempfile.mkdtemp(prefix="prss-options-")
    jobs = []
    serial = 0
    for name in ("n", "a", "k", "z"):
        for row in make_set_rows(name, n, r):
            serial += 1
            jobs.append((row, work, serial))
    with Pool(3) as pool:
        result = pool.map(run_row, jobs, chunksize=4)
    with gzip.open(out_path, "wt", encoding="utf-8") as f:
        for row in result:
            f.write(json.dumps(row, separators=(",", ":")) + "\n")
    import collections
    print(collections.Counter((x["set"], x["branch"]) for x in result), file=sys.stderr)


if __name__ == "__main__":
    main()
