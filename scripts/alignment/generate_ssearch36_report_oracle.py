#!/usr/bin/env python3
"""B09 WP114g (audit R15-14f, R15-14l) oracle of the PRINTED REPORT of `ssearch36` 36.3.8i (the installed program, FASTA 36.3.8i Nov 2022): the whole standard output and the whole standard error of
`ssearch36 -T 1 [options] query.fa library.fa` for every output format (`-m 0 .. 5, 7, 8, 8C, 8CC, 8CD, 8CB, 9, 9c, 9C, 9B, 9d, 9D, 9i, 9I, 10, A`), the display options (`-w -W -a -b -d -L -C -X -3 -i -U`), the scoring options
(`-s -f -g -r`), the statistics options (`-z -k -Z -F -E -H -M -v`), protein and nucleotide queries, libraries of one and of several sequences. Recipe of generate_prss_oracle.py and generate_prss_library_oracle.py:
`-T 1` (one worker thread), libfaketime with a frozen clock WITH a fractional second (the microsecond reading measured by a probe), a minimal environment (PATH, LC_ALL, LD_PRELOAD, FAKETIME), every row run TWICE and compared byte
for byte after masking the CPU-time fields, valgrind on every ~100th row and on every row that crashes, differs between the two runs or ends with a non-zero status.
A row the program does not answer deterministically (a crash such as the null pointer of a `gi|` title without a second `|` in the list of scores, a run that differs between two runs, a non-zero status) is written as `status = refused`
with the program's own failure as the proof (`rc`, `stderr`, `valgrind`): the port must refuse it, never approximate it.
Libraries are stored ONCE per file in the first line {"libraries": {name: fasta text}} (rows name them in `lib_name`); a row is
  {set, id, kind (protein | dna), argv (the options without the program, `-T 1` and the two file names), files (extra files such as matrix files), query (FASTA text), lib_name, usec (the microsecond reading the program saw),
   status (ok | refused), rc, stdout (CPU-time numbers masked), stderr, valgrind (clean | exit N: ... | not run)}.
Sets (>= 320 measured rows each; l1 and l2 are R15-14l): p1 protein alignment formats and display options, p2 protein tabular / summary formats, p3 protein scoring and statistics options, n1 nucleotide formats and strands, n2 nucleotide scoring and statistics
options, m1 libraries of 15 .. 60 sequences (repeated domains, several alignments of one sequence, long titles, `gi|` titles).
The generator writes only into its own work directory; it REFUSES an output path that is absolute, starts with `~` or has a `..` component.
Usage: python3 scripts/alignment/generate_ssearch36_report_oracle.py OUT.jsonl.gz [rows_per_set=340] [seed=20261224] [set=p1]   (needs ssearch36, libfaketime, valgrind)"""
import glob
import gzip
import json
import os
import random
import re
import subprocess
import sys
import tempfile

AA = "ARNDCQEGHILKMFPSTWYV"
FAKETIME_LIB = (glob.glob("/usr/lib/*/faketime/libfaketime.so.1") + ["/usr/lib/x86_64-linux-gnu/faketime/libfaketime.so.1"])[0]
PROBE = "import ctypes\nclass T(ctypes.Structure): _fields_=[('s',ctypes.c_long),('u',ctypes.c_long)]\nt=T(); ctypes.CDLL(None).gettimeofday(ctypes.byref(t),None); print(t.u)"
VALGRIND_EVERY = 100
ALL_SETS = ["p1", "p2", "p3", "n1", "n2", "m1", "l1", "l2"]

MATRICES = ["BL50", "BL62", "BL80", "P250", "OPT5", "VT200", "VT160", "P120", "VT120", "VT80", "MD40", "VT40", "MD20", "VT20", "MD10", "VT10"]
FORMATS_ALIGN = ["0", "1", "2", "3", "4", "5", "A", "10", "7"]
FORMATS_TAB = ["8", "8C", "8CC", "8CD", "8CB", "8Cl", "8CBs", "8CBsr", "8Ll", "8CCsr", "9", "9c", "9C", "9B", "9d", "9D", "9i", "9I"]


def fasta(title, seq, width=60):
    return ">" + title + "\n" + "\n".join(seq[i:i + width] for i in range(0, len(seq), width)) + "\n"


def rand(r, n, alpha):
    return "".join(r.choice(alpha) for _ in range(n))


def mutate(r, s, rate, alpha):
    out = []
    for c in s:
        x = r.random()
        if x < rate:
            out.append(r.choice(alpha))
        elif x < rate + 0.03:
            continue
        elif x < rate + 0.06:
            out.append(c)
            out.append(r.choice(alpha))
        else:
            out.append(c)
    return "".join(out)


def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


TITLE_TAILS = ["", "", "some description", "hypothetical protein", "kinase domain protein [Homo sapiens]", "x", "lib seq family A member", "uncharacterized protein with a rather long description that goes past the line"]


def make_library(r, nt, q, n, lengths, related, title_style):
    alpha = "ACGT" if nt else AA
    seqs = []
    for i in range(n):
        if r.random() < related:
            a = r.randint(0, max(0, len(q) // 3))
            b = r.randint(max(a + 10, len(q) // 2), len(q))
            frag = mutate(r, q[a:b], r.choice([0.02, 0.1, 0.25]), alpha)
            if nt and r.random() < 0.4:
                frag = revcomp(frag)
            s = rand(r, r.randint(0, 80), alpha) + frag + rand(r, r.randint(0, 80), alpha)
            if r.random() < 0.3:
                s += rand(r, 25, alpha) + mutate(r, frag[:r.randint(30, max(31, len(frag)))], 0.1, alpha)
        else:
            s = rand(r, r.choice(lengths), alpha)
        seqs.append(s)
    out = []
    for i, s in enumerate(seqs):
        tail = r.choice(TITLE_TAILS)
        if title_style == "gi":
            title = "gi|%d|ref|NP_%06d.1| %s" % (1000 + i, r.randint(0, 999999), tail)
        elif title_style == "sp":
            title = "sp|P%05d|NAME%d_HUMAN %s" % (r.randint(0, 99999), i, tail)
        elif title_style == "long":
            title = "lib%d %s %s" % (i, tail, rand(r, r.randint(20, 110), "abcdefghij  klm"))
        else:
            title = ("lib%d %s" % (i, tail)).strip()
        out.append(fasta(title, s))
    return "".join(out)


def make_query(r, nt, qlen):
    alpha = "ACGT" if nt else AA
    return fasta("q%d query sequence" % r.randint(0, 99), rand(r, qlen, alpha))


def nt_matrix_file(r):
    mat, mis = r.choice([(5, -4), (2, -3), (1, -1), (4, -5)])
    letters = "ACGTN"
    lines = ["# generated nucleotide matrix", "   " + "  ".join(letters)]
    for a in letters:
        row = []
        for b in letters:
            if a == "N" or b == "N":
                row.append("0")
            else:
                row.append(str(mat if a == b else mis))
        lines.append(a + "  " + "  ".join("%2s" % x for x in row))
    return "\n".join(lines) + "\n"


def pick(r, pool):
    return list(r.choice(pool))


def fmt_opt(r, formats):
    f = r.choice(formats)
    return ["-m", f]


DISPLAY = [[], [], ["-w", "80"], ["-w", "40"], ["-w", "120"], ["-W", "10"], ["-W", "30"], ["-a"], ["-d", "3"], ["-b", "2"], ["-b", "=4"], ["-L"], ["-C", "10"], ["-C", "6"], ["-Xb"], ["-XB"], ["-XI"], ["-XD"],
           ["-E", "100"], ["-E", "0.001"], ["-F", "1e-5"], ["-E", "10 0.1"], ["-H"], ["-z", "-1"], ["-z", "2"], ["-z", "4"], ["-k", "100"], ["-Z", "1000"], ["-3"]]
SCORING_P = [[], [], ["-s", "BL62"], ["-s", "BL80"], ["-s", "P120"], ["-s", "VT200"], ["-s", "OPT5"], ["-f", "-8", "-g", "-1"], ["-f", "-12", "-g", "-3"], ["-f", "-14", "-g", "-2"], ["-S"]]
# -z 6 is not in the pool: the program prints "statistics method: 6 not yet supported" a number of times that depends on the scan-time E-values (WP114g leftover L2)
STATS_P = [[], [], ["-z", "0"], ["-z", "1"], ["-z", "2"], ["-z", "3"], ["-z", "4"], ["-z", "5"], ["-z", "21"], ["-z", "-1"], ["-k", "100"], ["-k", "1000"], ["-Z", "1000"], ["-Z", "100000"], ["-F", "1e-5"], ["-E", "100"],
           ["-E", "0.001"], ["-E", "10 0.1"], ["-H"], ["-M", "100-400"], ["-M", "50-300"], ["-v", "10"], ["-N", "300"], ["-w", "80"], ["-d", "3"], ["-b", "3"], ["-a"]]
NT_STRAND = [[], [], ["-3"], ["-i"], ["-U"], ["-3", "-i"]]
NT_SCORING = [[], [], ["-r", "+3/-2"], ["-r", "+5/-4"], ["-r", "+1/-1"], ["-r", "+2/-3"], ["-f", "-10", "-g", "-2"], ["-f", "-16", "-g", "-4"], ["-f", "-8", "-g", "-1"], ["-s", "MATRIX"]]


SET_CONFIG = {
    "p1": dict(nt=0.0, n=[1, 2, 3, 5, 8], lens=[100, 200, 350], rel=0.55, styles=["plain", "plain", "sp", "long"]),
    "p2": dict(nt=0.0, n=[2, 3, 5, 8, 12], lens=[100, 200, 350], rel=0.55, styles=["plain", "plain", "sp", "long", "gi"]),
    "p3": dict(nt=0.0, n=[1, 3, 6, 10, 25, 40], lens=[60, 150, 400, 900], rel=0.5, styles=["plain"]),
    "n1": dict(nt=1.0, n=[1, 2, 3, 5, 8, 12], lens=[150, 300, 600], rel=0.55, styles=["plain", "plain", "sp", "long"]),
    "n2": dict(nt=1.0, n=[1, 3, 6, 10, 25], lens=[100, 300, 700], rel=0.5, styles=["plain"]),
    "l1": dict(nt=0.0, n=[1, 2, 3, 5, 8, 12], lens=[60, 150, 400, 900, 1500], rel=0.55, styles=["plain", "plain", "sp", "long"]),
    "l2": dict(nt=1.0, n=[1, 2, 3, 5, 8], lens=[100, 300, 700, 1500], rel=0.55, styles=["plain", "plain", "sp", "long"]),
    "m1": dict(nt=0.25, n=[15, 20, 30, 45, 60], lens=[60, 150, 300, 800], rel=0.6, styles=["plain", "gi", "long", "sp"]),
}


def decorate(r, text):
    """R15-14l: `@C:n` coordinate comments in the titles and lower-case residues (without -S the program reads them as upper case)."""
    out = []
    for rec in text.split(">")[1:]:
        lines = rec.split("\n")
        title, body = lines[0], "".join(lines[1:])
        if r.random() < 0.4:
            title += " @C:%d" % r.randint(1, 100000)
        if r.random() < 0.35:
            cut = r.randint(0, len(body))
            body = body[:cut].lower() + body[cut:] if r.random() < 0.5 else body.lower()
        out.append(fasta(title, body))
    return "".join(out)


def build_pool(set_name, r, size):
    cfg = SET_CONFIG[set_name]
    pool = []
    for i in range(size):
        nt = r.random() < cfg["nt"]
        qlen = r.choice([40, 80, 150, 300]) if not nt else r.choice([60, 120, 250, 400])
        qtext = make_query(r, nt, qlen)
        q = "".join(qtext.splitlines()[1:])
        lib = make_library(r, nt, q, r.choice(cfg["n"]), cfg["lens"], cfg["rel"], r.choice(cfg["styles"]))
        if set_name in ("l1", "l2"):
            qtext, lib = decorate(r, qtext), decorate(r, lib)
        pool.append((nt, qtext, lib))
    return pool


def _in_range(text, n):
    lo, hi = text.split("-")
    return (int(lo) if lo else 0) <= n <= (int(hi) if hi else 10 ** 9)


def cases(set_name, r, n_rows):
    pool = build_pool(set_name, r, 24)
    for i in range(n_rows):
        nt, qtext, lib = r.choice(pool)
        row = {"set": set_name, "id": i, "files": {}, "kind": "dna" if nt else "protein"}
        argv = []
        if set_name == "p1":
            argv += ["-m", r.choice(FORMATS_ALIGN)] + pick(r, DISPLAY) + (pick(r, DISPLAY) if r.random() < 0.4 else [])
        elif set_name == "p2":
            argv += ["-m", r.choice(FORMATS_TAB)]
            if r.random() < 0.15:
                argv += ["-m", r.choice(FORMATS_TAB + FORMATS_ALIGN)]
            argv += pick(r, DISPLAY) if r.random() < 0.5 else []
        elif set_name == "p3":
            argv += pick(r, SCORING_P) + pick(r, STATS_P) + (pick(r, STATS_P) if r.random() < 0.3 else [])
            if r.random() < 0.4:
                argv += ["-m", r.choice(["0", "1", "2", "9", "9c", "8C", "10", "A"])]
        elif set_name == "n1":
            argv += ["-m", r.choice(FORMATS_ALIGN + FORMATS_TAB)] + pick(r, NT_STRAND) + (pick(r, DISPLAY) if r.random() < 0.4 else [])
        elif set_name == "n2":
            sc = pick(r, NT_SCORING)
            if sc[:2] == ["-s", "MATRIX"]:
                row["files"]["matrix.mat"] = nt_matrix_file(r)
                sc = ["-s", "matrix.mat"]
            argv += sc + pick(r, NT_STRAND) + pick(r, STATS_P) + (pick(r, DISPLAY) if r.random() < 0.3 else [])
            if r.random() < 0.4:
                argv += ["-m", r.choice(["0", "1", "2", "9", "9c", "8C", "10", "A"])]
        elif set_name in ("l1", "l2"):
            # -N n: the reader's sequence length (n >= 161 leaves room for the 150-residue overlap), -S on upper-case data only; a few rows with a -N that the program does not survive (refused with proof)
            if r.random() < 0.975:
                argv += r.choice([[], ["-N", "161"], ["-N", "170"], ["-N", "200"], ["-N", "300"], ["-N", "500"], ["-N", "1000"], ["-N", "2000"], ["-N", "400", "-N", "250"]])
            else:
                argv += ["-N", r.choice(["40", "60", "100", "149", "157", "160"])]
            argv += r.choice([[], [], ["-m", "10"], ["-m", "8C"], ["-m", "9c"], ["-m", "0"], ["-m", "3"], ["-m", "4"], ["-m", "A"], ["-d", "3"], ["-b", "3"], ["-a"], ["-w", "80"], ["-L"], ["-E", "100"]])
            if nt:
                argv += r.choice([[], [], ["-3"], ["-i"]])
            if "-S" not in argv and r.random() < 0.1 and not any(c.islower() for c in "".join(x for x in (qtext + lib).split("\n") if not x.startswith(">"))):
                argv += ["-S"]
        else:  # m1
            argv += ["-m", r.choice(["0", "1", "2", "3", "9", "9c", "8C", "10", "A"])] + pick(r, DISPLAY) + (pick(r, NT_STRAND) if nt else [])
        # a -M range that holds no library sequence makes the program list nothing and read uninitialised memory in its statistics (WP114f, refused with proof): the oracle keeps the ranges that hold a sequence
        lengths = [len("".join(rec.splitlines()[1:])) for rec in lib.split(">")[1:]]
        for k in range(len(argv) - 1):
            if argv[k] == "-M" and not any(_in_range(argv[k + 1], n) for n in lengths):
                lo = r.choice(lengths)
                argv[k + 1] = "%d-%d" % (max(0, lo - r.randint(0, 40)), lo + r.randint(0, 200))
        row["argv"] = argv
        row["query"] = qtext
        row["library"] = lib
        row["usec_requested"] = r.randint(0, 999999)
        yield row


def run_program(argv, files, env, cwd, timeout=30):
    for name, text in files.items():
        with open(os.path.join(cwd, name), "w", newline="") as f:
            f.write(text)
    return subprocess.run(["/usr/bin/ssearch36", "-T", "1"] + argv, cwd=cwd, env=env, capture_output=True, timeout=timeout)


def mask(s):
    return re.sub(r"(Scan time:|Display time:)\s+[0-9.]+", r"\1 X", s)


def measure(row, lib_name, workdir):
    files = {"q.fa": row["query"], "l.fa": row["library"], **row["files"]}
    argv = row["argv"] + ["q.fa", "l.fa"]
    env = {"PATH": "/usr/bin:/bin", "LC_ALL": "C", "LD_PRELOAD": FAKETIME_LIB, "FAKETIME": "2026-01-01 00:00:00.%06d" % row["usec_requested"]}
    seen = int(subprocess.run([sys.executable, "-I", "-c", PROBE], env=env, capture_output=True, text=True, timeout=60).stdout)
    runs = []
    for _ in range(2):
        try:
            p = run_program(argv, files, env, workdir)
            runs.append((p.returncode, mask(p.stdout.decode("latin-1")), p.stderr.decode("latin-1")))
        except subprocess.TimeoutExpired:
            runs.append((-999, "", "timeout"))
            runs.append(runs[0])   # a run that does not end within the limit is not repeated
            break
    out = {k: row[k] for k in ("set", "id", "kind", "argv")}
    if row["files"]:
        out["files"] = row["files"]
    out.update(query=row["query"], lib_name=lib_name, usec=seen)
    rc, so, se = runs[0]
    stable = runs[0] == runs[1]
    if rc == 0 and stable:
        out.update(status="ok", rc=0, stdout=so, stderr=se)
    else:
        out.update(status="refused", rc=rc, stdout="", stderr=se[-300:], nondeterministic=not stable)
    out["valgrind"] = "not run"
    if any(x[0] == -999 for x in runs):
        out["valgrind"] = "skipped: the run does not end (no end within %d s)" % 30
    return out, argv, files, env


def valgrind(argv, files, env, workdir):
    try:
        for name, text in files.items():
            with open(os.path.join(workdir, name), "w", newline="") as f:
                f.write(text)
        p = subprocess.run(["valgrind", "--error-exitcode=99", "-q", "/usr/bin/ssearch36", "-T", "1"] + argv, cwd=workdir, env=env, capture_output=True, timeout=900)
        err = p.stderr.decode("latin-1").strip().splitlines()
        first = next((x for x in err if "==" in x), err[0] if err else "")
        return "clean" if p.returncode == 0 else "exit %d: %s" % (p.returncode, first[:200])
    except subprocess.TimeoutExpired:
        return "timeout"


def safe_output(path):
    if os.path.isabs(path) or path.startswith("~") or ".." in path.replace("\\", "/").split("/"):
        sys.exit("refusing output path: " + path)


def main():
    out_path = sys.argv[1]
    safe_output(out_path)
    rows_per_set = int(sys.argv[2]) if len(sys.argv) > 2 else 340
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 20261224
    set_name = sys.argv[4] if len(sys.argv) > 4 else "p1"
    r = random.Random(seed * 31 + ALL_SETS.index(set_name))
    rows, libs = [], {}
    with tempfile.TemporaryDirectory() as workdir:
        for k, row in enumerate(cases(set_name, r, rows_per_set)):
            key = next((k2 for k2, v in libs.items() if v == row["library"]), None)
            if key is None:
                key = "l%04d" % len(libs)
                libs[key] = row["library"]
            res, argv, files, env = measure(row, key, workdir)
            if (k % VALGRIND_EVERY == 0 or res["status"] == "refused") and not res["valgrind"].startswith("skipped"):
                res["valgrind"] = valgrind(argv, files, env, workdir)
            rows.append(res)
            if k % 50 == 0:
                print(set_name, k, res["status"], file=sys.stderr)
    lines = [json.dumps({"libraries": libs}, separators=(",", ":"))] + [json.dumps(res, separators=(",", ":")) for res in rows]
    with open(out_path, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, compresslevel=9, mtime=0) as gz:   # deterministic gzip, as compress_test_data.py
        gz.write(("\n".join(lines) + "\n").encode("utf-8"))
    ok = sum(1 for x in rows if x["status"] == "ok")
    print("%s: %d rows, %d ok, %d refused" % (set_name, len(rows), ok, len(rows) - ok), file=sys.stderr)


if __name__ == "__main__":
    main()
