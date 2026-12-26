#!/usr/bin/env python3
"""B09 WP114f (audit R15-14e) oracle of the statistics of `ssearch36` for LIBRARIES OF SEVERAL SEQUENCES, measured from the installed `ssearch36` 36.3.8i. Recipe of generate_prss_oracle.py / generate_prss_oracle_dna.py:
`-T 1` (one worker thread), libfaketime with a frozen clock WITH a fractional second, the microsecond reading measured by a probe, a minimal environment (PATH, LC_ALL, LD_PRELOAD, FAKETIME), every row run TWICE and compared byte for byte
after masking the CPU-time fields, valgrind on every ~100th row and on every row that differs, fails, prints a warning or uses an undefined parameter cell.

What a library of several sequences reaches that one library sequence does not (comp_lib9.c / compacc2.c / scaleswn.c of FASTA 36.3.8i):
  * with fewer best entries than shuffles (`nbest < -k`) the best library sequences are shuffled `shuff_mult = (k + 1) / ndiff` times each and the statistics are those of the shuffled scores of SEVERAL lengths: the length regression
    `proc_hist_r` / `fit_llen` / `fit_llens` (`-z 1`, `-z 5`), `proc_hist_ri` / `fit_llen2` (`-z 4`), the bin trimming, the histogram of the Z-scores and its Kolmogorov-Smirnov line;
  * with at least `-k` best entries the statistics are those of the LIBRARY scores themselves (`do_trim = 1`): the censored maximum-likelihood fit `mle_cen` with `fc > 0` (`-z 2`), the z-trim of `proc_hist_n` / `proc_hist_r` /
    `proc_hist_ri`, the fall-back to the Altschul/Gish parameters below 84 scores, the sample counts `statistics sampled from N (M) to K sequences`;
  * `-z 21 .. 26`: a second estimate from the shuffles of the best library sequences (`Statistics E2:`, the column `E2()`), `-z 11 .. 19`: the library is shuffled inside the scan, `-z 6` with a composition per sequence;
  * the options that need a library: `-M min-max` (library length range), `-Z` (database size), `-E` (E-value cut-off, which also decides how many sequences are shuffled for the second estimate);
  * nucleotide libraries (both strands, `-3`, `-i`, `-U`, every nucleotide matrix of the earlier oracles).
Sets (field `set`, >= 320 measured rows each):
  a   shuffle path, `-z 1` / `-z 5` (the default regression), 2 .. 60 sequences, protein;
  b   shuffle path, the other flags `-z 0 / 2 / 3 / 4`, 2 .. 60 sequences, protein (`-z 4` = `proc_hist_ri`);
  c   library-score path with fewer than 84 library scores (`-k` 10 .. 80, 10 .. 83 sequences), protein: unscaled, censored MLE, Altschul/Gish fall-back, `-z 3`;
  d   library-score path with 84 .. 400 sequences (`-k` 10 .. 80): the z-trim, `fit_llen` / `fit_llens` / `fit_llen2` on library scores, the histogram and its KS line;
  e   the second estimate `-z 21 .. 26`, `-z 20,B`, `-z 31 ..` with the library-score path, `-E` from 0.001 to 100000;
  f   `-z 11 .. 19` (the scan shuffles), `-z 10 / 20`, protein;
  g   `-z 6` (MLE-2), shuffle and library-score path, protein and nucleotide;
  h   nucleotide libraries (`-n`), both strands, `-3`, `-i`, `-U`, `-r`, matrix files, every flag;
  i   options: `-M` range, `-Z` database size, `-v` window, `-k` above 1000, short and empty sequences, duplicate sequences, lower case, matrices, gap costs.
Output: one JSON object per line, gzip: the inputs (set, id, kind, query, library = [[name, sequence], ...], the options), `usec` (measured), `branch` (`mle`, `mle_cen`, `regression`, `regression_i`, `unscaled`, `ag`, `mle2`, `nostats` or `refused`), `block` (the lines of the program
between `Library:` and `Algorithm:`: residues line, histogram, statistics lines), `params_line`, `list_header`, `list_lines`, `aln` (the first line of each alignment block: `s-w opt` with Z-score, bits, E), `warnings` (stderr), `valgrind`,
`ag_undefined` (the Altschul/Gish cell of the scan stage is undefined).
The generator writes only into its own work directory; it REFUSES an output path that is absolute, starts with `~` or has a `..` component.
Usage: python3 scripts/alignment/generate_prss_library_oracle.py OUT.jsonl.gz [rows_per_set=320] [seed=20261223] [sets=a,b,c,d,e,f,g,h,i]   (needs ssearch36, libfaketime, valgrind)"""
import gzip
import json
import math
import os
import random
import re
import subprocess
import sys
import tempfile
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import generate_prss_oracle as base  # noqa: E402
import generate_prss_oracle_dna as dna  # noqa: E402

AA = base.AA
VALGRIND_EVERY = 100
TIMEOUT = 40
ALL_SETS = ["a", "b", "c", "d", "e", "f", "g", "h", "i", "j", "k", "l"]
ROW_FACTOR = {"a": 1.1, "b": 1.1, "c": 1.15, "d": 1.15, "e": 1.5, "f": 1.3, "g": 2.2, "h": 1.5, "i": 1.4, "j": 1.15, "k": 1.2, "l": 1.7}


def lib_lengths(r, n, style):
    """Lengths of the library sequences. Styles span the 10 ln(n) bins of the length regression (LENGTH_CUTOFF 10, MAX_LLEN 200)."""
    if style == "narrow":
        mid = r.randint(60, 300)
        return [max(1, mid + r.randint(-5, 5)) for _ in range(n)]
    if style == "same":
        mid = r.randint(20, 300)
        return [mid] * n
    if style == "short":
        return [r.randint(10, 60) for _ in range(n)]
    if style == "wide":
        return [int(math.exp(r.uniform(math.log(12), math.log(1500)))) for _ in range(n)]
    if style == "huge":
        return [int(math.exp(r.uniform(math.log(30), math.log(4000)))) for _ in range(n)]
    if style == "tiny":
        return [r.randint(1, 14) for _ in range(n)]
    return [int(math.exp(r.uniform(math.log(30), math.log(500)))) for _ in range(n)]


def make_member(r, dna_mode, q, length, kind, core, w):
    rnd = (lambda n, ww=None: dna.rd(r, n, ww)) if dna_mode else (lambda n, ww=None: base.rand(r, n, ww))
    mut = (lambda s, p: dna.mutate(r, s, p)) if dna_mode else (lambda s, p: base.mutate(r, s, p))
    if kind == "related" and core:
        piece = mut(core, r.choice([0.0, 0.05, 0.15, 0.3]))
        if dna_mode and r.random() < 0.4:
            piece = dna.rc(piece)
        pad = max(0, length - len(piece))
        left = r.randint(0, pad)
        return rnd(left) + piece + rnd(pad - left)
    if kind == "skewed":
        return rnd(length, w)
    if kind == "repeat":
        unit = rnd(r.randint(1, 3 if not dna_mode else 4))
        return (unit * (length // len(unit) + 1))[:length]
    if kind == "lowcomp" and dna_mode:
        return "".join(r.choice(["A", "T"]) if r.random() < 0.9 else r.choice("ACGT") for _ in range(length))
    return rnd(length)


def make_library(r, dna_mode, q, n, style, related, kinds=None):
    lens = lib_lengths(r, n, style)
    core = None
    if q and len(q) >= 20:
        a = r.randint(0, len(q) // 3)
        core = q[a:a + r.randint(15, max(16, min(len(q) - a, 120)))]
    w = None if dna_mode else base.skew(r)
    if dna_mode:
        w = [r.choice([1, 3, 6, 10]) for _ in "ACGT"]
    kinds = kinds or ["unrelated"] * 6 + ["skewed"] * 2 + ["repeat", "lowcomp"]
    out = []
    for i in range(n):
        kind = "related" if r.random() < related else r.choice(kinds)
        seq = make_member(r, dna_mode, q, lens[i], kind, core, w)
        name = "s%d" % i
        if r.random() < 0.5:
            name += " " + r.choice(["desc", "hypothetical protein", "x", "lib seq %d" % i, "family A"])
        out.append([name, seq])
    return out


def make_query(r, dna_mode, kind=None):
    if dna_mode:
        n = r.choice([r.randint(12, 60), r.randint(40, 200), r.randint(100, 400)])
        kind = kind or r.choice(["plain", "plain", "plain", "skewed", "repeat"])
        if kind == "skewed":
            return dna.rd(r, n, [r.choice([1, 3, 6, 10]) for _ in "ACGT"])
        if kind == "repeat":
            unit = dna.rd(r, r.randint(1, 4))
            return unit * max(4, n // len(unit))
        return dna.rd(r, n)
    n = r.choice([r.randint(12, 60), r.randint(40, 200), r.randint(100, 400)])
    kind = kind or r.choice(["plain", "plain", "plain", "skewed", "repeat"])
    if kind == "skewed":
        return base.rand(r, n, base.skew(r))
    if kind == "repeat":
        unit = base.rand(r, r.randint(1, 3))
        return unit * max(4, n // len(unit))
    return base.rand(r, n)


def new_row(set_name, i, r):
    return {"set": set_name, "id": i, "dna": False, "strand": "", "rna": False, "matrix_mode": "default", "r_mat": None, "r_mis": None, "matrix_text": None, "matrix": None, "gapopen": None, "gapext": None,
            "zflag": 1, "zflag2": None, "zform": ",", "window": 0, "k": 500, "ecut": None, "range": None, "dbsize": None, "usec_requested": r.randint(0, 999999), "bd": None, "hist": r.random() < 0.5, "u_first": False}


def pick_matrix(r, row):
    row["matrix"] = r.choice(base.MATRICES)
    row["gapopen"], row["gapext"] = r.choice(base.GAPS.get(row["matrix"], base.DEFAULT_GAPS))
    if r.random() < 0.5:
        row["matrix"], row["gapopen"], row["gapext"] = None, None, None


def pick_dna_options(r, row, strands=True):
    row["dna"] = True
    if strands:
        row["strand"] = r.choice(["", "", "", "-3", "-i", "-U", "-U -i"])
        row["rna"] = "-U" in row["strand"]
    mode = r.choice(["default", "default", "default", "r", "r", "file"])
    row["matrix_mode"] = mode
    if mode == "r":
        row["r_mat"], row["r_mis"] = r.choice([(5, -4), (3, -2), (1, -3), (2, -3), (4, -5), (1, -1), (2, -1), (r.randint(1, 9), -r.randint(1, 9))])
    elif mode == "file":
        row["matrix_text"] = dna.matrix_text(r, r.choice(["acgt", "acgt", "perm", "acgtn", "full", "full"]))
        if "-U" in row["strand"]:
            # option order: a matrix file read after -U changes the query type back to DNA (initfa.c, case 's'); -s FILE -U keeps RNA
            row["u_first"] = r.random() < 0.5
            if row["u_first"]:
                row["rna"] = False
    if r.random() < 0.4:
        row["gapopen"], row["gapext"] = dna.gap_pair(r, True)


# ---- sets j and k: libraries that fill several reader chains, are sampled (more than 60000 sequences) or hold sequences longer than the reader's buffer ----
BIG_LIBS = None
MAXN = {False: 45000, True: 150000}
# (name, nucleotide, number of sequences): chain sizes are 1875 (protein) and 625 (nucleotide) sequences, the statistics array and the best-score array hold 60000
BIG_SPECS = [("P1900", False, 1900), ("P3751", False, 3751), ("P7501", False, 7501), ("P30000", False, 30000), ("P60001", False, 60001), ("P62000", False, 62000), ("P63750", False, 63750), ("P70000", False, 70000),
             ("P90000", False, 90000), ("D1300", True, 1300), ("D2500", True, 2500), ("D30001", True, 30001), ("D40000", True, 40000), ("D60001", True, 60001), ("D65000", True, 65000), ("D80000", True, 80000)]


def big_libs():
    """The libraries of set j (built once, the same in every run): families of related sequences in a background of random ones, short sequences to keep the files small."""
    global BIG_LIBS
    if BIG_LIBS is None:
        rr = random.Random(777)
        BIG_LIBS = {}
        for name, is_dna, n in BIG_SPECS:
            rnd = (lambda m: dna.rd(rr, m)) if is_dna else (lambda m: base.rand(rr, m))
            mut = (lambda s, p: dna.mutate(rr, s, p)) if is_dna else (lambda s, p: base.mutate(rr, s, p))
            lo, hi = (22, 40) if is_dna else (12, 32)
            roots = [rnd(rr.randint(lo, hi)) for _ in range(max(8, n // 1500))]
            members = []
            for i in range(n):
                if rr.random() < 0.02:
                    seq = mut(rr.choice(roots), rr.choice([0.05, 0.15, 0.3]))
                else:
                    seq = rnd(rr.randint(lo, hi))
                members.append(["s%d" % i, seq])
            BIG_LIBS["j-" + name] = (is_dna, members, roots)
    return BIG_LIBS


def long_sequence(r, is_dna, n, q, plant):
    """A long sequence that compresses well (a random block repeated with point mutations) with a copy of the query planted at the given positions."""
    rnd = (lambda m: dna.rd(r, m)) if is_dna else (lambda m: base.rand(r, m))
    mut = (lambda s, p: dna.mutate(r, s, p)) if is_dna else (lambda s, p: base.mutate(r, s, p))
    block = rnd(r.choice([700, 997, 1500, 3000]))
    parts = []
    size = 0
    while size < n:
        piece = mut(block, 0.02)
        parts.append(piece)
        size += len(piece)
    s = "".join(parts)[:n]
    for pos in plant:
        pos = max(0, min(n - len(q), pos))
        s = s[:pos] + mut(q, 0.1) + s[pos + len(q):]
    return s[:n] if len(s) >= n else s + rnd(n - len(s))


def make_row_big(set_name, i, r):
    row = new_row(set_name, i, r)
    if set_name == "j":
        libs = big_libs()
        name = r.choice(sorted(libs))
        is_dna, members, roots = libs[name]
        row["lib_name"] = name
        row["zflag"] = r.choice([1, 1, 1, 5, 4, 0, 2, 3, 6, 11, 12, 14, 21, 22, 25, 31, 20, 16, 26])
        if row["zflag"] in (20, 31):
            row["zflag2"] = r.choice([None, 1, 2, 4])
        row["k"] = r.choice([500, 500, 200, 100, 1000, 40, 20, 300])
        if is_dna:
            q = dna.mutate(r, r.choice(roots), 0.1) if r.random() < 0.7 else dna.rd(r, r.randint(25, 80))
            if len(q) < 25:
                q = q + dna.rd(r, 30)
            pick_dna_options(r, row)
            row["dna"] = True
        else:
            q = base.mutate(r, r.choice(roots), 0.1) if r.random() < 0.7 else base.rand(r, r.randint(20, 80))
            pick_matrix(r, row)
        sel = r.random()
        if sel < 0.2:
            row["range"] = r.choice(["15-30", "20-0", "-28", "14-26", "25-40"])
        elif sel < 0.3:
            row["dbsize"] = r.choice([1, 100, 100000, 12345678])
        elif sel < 0.4:
            row["window"] = r.choice([3, 5, 8, 10])
        row["ecut"] = r.choice([None, None, 0.001, 0.1, 1, 30])
        row["query"], row["library"] = q, members
        row["p_flag"] = (not is_dna) and sum(q.upper().count(c) for c in "ACGTUN") / len(q) > 0.85
        row["kind"] = name
        return row
    # set k: sequences longer than the reader buffer (45000 residues, 150000 nucleotides) and the line widths of the library file
    is_dna = r.random() < 0.4
    maxn = MAXN[is_dna]
    rnd = (lambda m: dna.rd(r, m)) if is_dna else (lambda m: base.rand(r, m))
    q = rnd(r.randint(25, 90))
    near = [maxn - 20, maxn - 11, maxn - 10, maxn - 9, maxn - 1, maxn, maxn + 1, maxn + 140, maxn + 150, maxn + 151, 2 * maxn - 160, 2 * maxn - 150, 2 * maxn - 140, 2 * maxn - 1, 2 * maxn, 2 * maxn + 5]
    longs = []
    for _ in range(r.choice([1, 1, 1, 2, 3])):
        n = r.choice(near) if r.random() < 0.7 else r.randint(maxn - 200, 3 * maxn)
        pos = [r.choice([maxn - 60, maxn - 30, maxn - 150, maxn + 50, maxn * 2 - 200, n // 2, n - 70, r.randint(0, n)]) for _ in range(r.randint(1, 3))]
        longs.append(long_sequence(r, is_dna, n, q, pos))
    style = r.choice(["small", "small", "medium", "medium", "big"])
    n_small = {"small": r.randint(2, 12), "medium": r.randint(30, 160), "big": r.randint(200, 400)}[style]
    members = make_library(r, is_dna, q, n_small, r.choice(["mixed", "short", "wide"]), r.choice([0.0, 0.1, 0.3]))
    if r.random() < 0.3:
        for _ in range(r.randint(1, 3)):
            members.append(["t%d" % r.randint(0, 99), rnd(r.randint(0, 3))])
    for j, s in enumerate(longs):
        members.insert(r.randint(0, len(members)), ["long%d_%d" % (j, len(s)), s])
    row["zflag"] = r.choice([1, 1, 5, 4, 0, 2, 3, 6, 11, 21, 31, 12, 25])
    row["k"] = r.choice([500, 500, 200, 100, 1000, 40, 20, 60])
    if is_dna:
        pick_dna_options(r, row)
        row["dna"] = True
    else:
        pick_matrix(r, row)
    sel = r.random()
    if sel < 0.2:
        row["range"] = r.choice(["100-0", "-%d" % (maxn - 100), "%d-0" % (maxn - 5000), "40-400", "%d-%d" % (maxn - 100, 2 * maxn)])
    elif sel < 0.3:
        row["dbsize"] = r.choice([10, 1000, 100000])
    elif sel < 0.4:
        row["window"] = r.choice([5, 10, 30])
    row["line_width"] = r.choice([None, None, None, 50, 60, 61, 70, 80, 100, 7, 10, 11, 13])
    row["ecut"] = r.choice([None, None, 0.001, 1, 100])
    row["query"], row["library"] = q, members
    row["p_flag"] = (not is_dna) and sum(q.upper().count(c) for c in "ACGTUN") / len(q) > 0.85
    row["kind"] = "k/%s/%s/%s" % ("dna" if is_dna else "aa", style, ",".join(str(len(s)) for s in longs))
    return row


def make_row(set_name, i, r):
    if set_name in ("j", "k"):
        return make_row_big(set_name, i, r)
    row = new_row(set_name, i, r)
    dna_mode = False
    n_seq, style, related = 5, "mixed", 0.15
    if set_name == "a":
        n_seq = r.choice([2, 3, 4, 5, 6, 7, 8, 10, 12, 15, 20, 30, 40, 60])
        style = r.choice(["mixed", "wide", "wide", "huge", "short", "narrow", "same"])
        row["zflag"] = r.choice([1, 1, 1, 5, 5, 4])
        row["k"] = r.choice([500, 500, 200, 1000, 300, 100, 250, 400, 51, 84, 333, 128, 777])
        related = r.choice([0.0, 0.1, 0.2, 0.5])
    elif set_name == "b":
        n_seq = r.choice([2, 3, 5, 8, 10, 15, 20, 30, 45, 60])
        style = r.choice(["mixed", "wide", "huge", "short", "narrow"])
        row["zflag"] = r.choice([0, 2, 3, 4, 4, 0, 2, 3, 1, 5])
        row["k"] = r.choice([500, 500, 200, 100, 300, 120, 51, 11, 25, 70])
        related = r.choice([0.0, 0.1, 0.3])
    elif set_name == "c":
        n_seq = r.randint(10, 83)
        style = r.choice(["mixed", "wide", "huge", "short", "narrow", "same"])
        row["zflag"] = r.choice([0, 1, 1, 2, 2, 3, 4, 5, 5, 6][: 9])
        row["k"] = r.choice([10, 12, 15, 20, 25, 30, 40, 50, 60, 70, 80, n_seq, n_seq - 1, max(10, n_seq // 2)])
        related = r.choice([0.0, 0.05, 0.15, 0.3])
    elif set_name == "d":
        n_seq = r.choice([84, 85, 90, 100, 120, 150, 200, 250, 300, 400, r.randint(84, 400)])
        style = r.choice(["mixed", "mixed", "wide", "huge", "short", "narrow"])
        row["zflag"] = r.choice([1, 1, 1, 2, 4, 4, 5, 5, 0, 2])
        row["k"] = r.choice([10, 12, 15, 20, 30, 40, 60, 80, 50, 25])
        related = r.choice([0.0, 0.03, 0.05, 0.1, 0.2])
    elif set_name == "e":
        n_seq = r.choice([10, 15, 20, 30, 50, 84, 100, 150, 200, 300])
        style = r.choice(["mixed", "wide", "huge", "short", "narrow"])
        row["zflag"] = r.choice([21, 22, 23, 24, 25, 21, 22, 24, 25, 20, 20, 31, 32, 34, 35, 41, 26, 36])
        if row["zflag"] in (20, 31, 32, 33, 34, 35, 36, 41):
            row["zflag2"] = r.choice([None, None, 1, 2, 4, 5, 6, 3, 0])
            row["zform"] = r.choice([",", " "])
        row["k"] = r.choice([10, 12, 15, 20, 30, 40, 50, 60, 80, 8, 5, 3, 9])
        related = r.choice([0.0, 0.05, 0.1, 0.2, 0.4])
        row["ecut"] = r.choice([None, None, None, 0.01, 0.0001, 1, 100, 100000, 1e-30])
    elif set_name == "f":
        n_seq = r.choice([2, 3, 5, 8, 10, 15, 20, 30, 60, 100, 200])
        style = r.choice(["mixed", "wide", "huge", "short"])
        row["zflag"] = r.choice([11, 12, 13, 14, 15, 16, 17, 18, 19, 10, 11, 12, 14, 15, 20, 11, 15])
        if row["zflag"] == 20:
            row["zflag2"] = r.choice([None, 1, 2, 4, 5, 6])
        row["k"] = r.choice([10, 15, 20, 30, 40, 60, 80, 100, 250, 500])
        related = r.choice([0.0, 0.1, 0.3])
    elif set_name == "g":
        n_seq = r.choice([2, 3, 5, 8, 10, 15, 20, 30, 60, 100, 150, 250])
        style = r.choice(["mixed", "wide", "huge", "short"])
        row["zflag"] = r.choice([6, 6, 6, 6, 16, 26, 36, 6, 1, 2])
        row["k"] = r.choice([500, 500, 100, 250, 20, 40, 60, 80, 15, 12, 300])
        related = r.choice([0.0, 0.1, 0.2, 0.5])
        dna_mode = r.random() < 0.4
        if row["zflag"] == 26 or row["zflag"] == 36:
            row["zflag2"] = r.choice([None, 6, 6, 2])
    elif set_name == "h":
        dna_mode = True
        n_seq = r.choice([2, 3, 5, 8, 10, 15, 20, 30, 45, 60, 84, 100, 150, 250])
        style = r.choice(["mixed", "wide", "huge", "short", "narrow"])
        row["zflag"] = r.choice([1, 1, 1, 5, 4, 0, 2, 3, 6, 21, 22, 24, 25, 11, 12, 14, 31, 20])
        row["k"] = r.choice([500, 500, 200, 100, 1000, 40, 20, 30, 60, 80, 12, 10, 51, 333])
        related = r.choice([0.0, 0.1, 0.3])
        if row["zflag"] == 20:
            row["zflag2"] = r.choice([None, 1, 2, 4])
    elif set_name == "l":
        # -z 4 (proc_hist_ri, the iterated outlier removal of the length regression): libraries with enough length bins, protein and nucleotide
        n_seq = r.choice([30, 45, 60, 84, 100, 150, 200, 300, 400])
        style = r.choice(["mixed", "wide", "wide", "huge", "narrow"])
        row["zflag"] = r.choice([4, 4, 4, 4, 4, 14, 24])
        row["k"] = r.choice([500, 200, 100, 300, 50, 120, 40, 30, 20, 11])
        related = r.choice([0.0, 0.05, 0.1, 0.3])
        dna_mode = r.random() < 0.35
    else:  # i
        n_seq = r.choice([2, 3, 5, 8, 10, 15, 20, 30, 45, 60, 100])
        style = r.choice(["mixed", "wide", "huge", "short", "tiny", "same"])
        row["zflag"] = r.choice([1, 1, 1, 5, 4, 0, 2, 21, 11])
        row["k"] = r.choice([500, 500, 1001, 1200, 2000, 5000, 100, 40, 15, 20, 80, 250])
        related = r.choice([0.0, 0.1, 0.3])
        dna_mode = r.random() < 0.25

    q = make_query(r, dna_mode)
    if set_name in ("h", "g") and dna_mode:
        pass
    members = make_library(r, dna_mode, q, n_seq, style, related)
    if dna_mode:
        pick_dna_options(r, row, strands=set_name in ("h", "g", "i") or True)
        row["dna"] = True
        if set_name == "g" and row["zflag"] in (6, 16, 26, 36) and r.random() < 0.5:
            row["strand"] = r.choice(["", "-3", "-i"])
            row["rna"], row["u_first"] = False, False
    else:
        pick_matrix(r, row)
    if set_name == "h":
        # IUPAC letters, U, lower case in some sequences
        if r.random() < 0.3:
            letters = r.choice([dna.IUPAC, "RYKM", "N", "acgt", "U"])
            rate = r.choice([0.02, 0.05, 0.15])
            members = [[nm, dna.sprinkle(r, sq, letters, rate)] for nm, sq in members]
        if r.random() < 0.15:
            members = [[nm, sq.lower()] for nm, sq in members]
        if r.random() < 0.1:
            qq = list(q)
            for _ in range(r.randint(1, 3)):
                qq[r.randrange(len(qq))] = r.choice("Xx")
            q = "".join(qq)
    if set_name == "i":
        sel = r.random()
        if sel < 0.25:   # -M range
            lens = sorted(len(sq) for _, sq in members)
            lo = lens[r.randrange(len(lens))]
            hi = lens[r.randrange(len(lens))]
            lo, hi = min(lo, hi), max(lo, hi)
            row["range"] = r.choice(["%d-%d" % (lo, hi), "%d-%d" % (lo, hi), "%d-%d" % (max(1, lo - 3), hi + 3), "-%d" % hi, "%d-" % lo if False else "%d-0" % lo])
        elif sel < 0.45:   # -Z
            row["dbsize"] = r.choice([1, 10, 100, 1000, 100000, 12345678, 3])
        elif sel < 0.60:   # short and empty sequences
            for _ in range(r.randint(1, 3)):
                members.append(["t%d" % r.randint(0, 99), (dna.rd(r, r.randint(0, 9)) if dna_mode else base.rand(r, r.randint(0, 9)))])
            r.shuffle(members)
        elif sel < 0.75:   # duplicates
            for _ in range(r.randint(1, 4)):
                src = r.choice(members)
                members.append(["dup%d" % r.randint(0, 99), src[1]])
            r.shuffle(members)
        elif sel < 0.85:
            row["window"] = r.choice([3, 5, 8, 10, 20, 30])
        elif sel < 0.92:
            members = [[nm, sq.lower()] for nm, sq in members]
        else:
            row["ecut"] = r.choice([0.001, 1, 100, 100000])
        row["strand"] = row["strand"] if dna_mode else ""
    if set_name in ("a", "b", "c", "d", "f") and r.random() < 0.08:
        row["window"] = r.choice([5, 10, 20])
    if set_name in ("a", "b", "c", "d") and r.random() < 0.12:
        row["range"] = None
        lens = sorted(len(sq) for _, sq in members)
        lo, hi = lens[len(lens) // 5], lens[-1 - len(lens) // 5]
        row["range"] = "%d-%d" % (lo, hi)
    if row["ecut"] is None and set_name not in ("e",):
        row["ecut"] = r.choice([None, None, 100000])
    row["query"], row["library"] = q, members
    # without -n / -p the program reads the query as DNA when more than 85 % of it is A, C, G, T, U or N (comp_lib9.c): such protein queries get an explicit -p
    row["p_flag"] = (not dna_mode) and sum(q.upper().count(c) for c in "ACGTUN") / len(q) > 0.85
    row["kind"] = "%s/%d/%s" % ("dna" if dna_mode else "aa", n_seq, style)
    return row


def command(row, qf, lf, matrix_file):
    cmd = ["/usr/bin/ssearch36", "-T", "1", "-q"]
    if row["dna"]:
        cmd += ["-n"]
    elif row.get("p_flag"):
        cmd += ["-p"]
    zarg = str(row["zflag"]) if row.get("zflag2") is None else "%d%s%d" % (row["zflag"], row["zform"], row["zflag2"])
    cmd += ["-k", str(row["k"]), "-z", zarg]
    if row.get("hist"):
        cmd += ["-H"]
    if row["window"]:
        cmd += ["-v", str(row["window"])]
    strand_late = row["strand"] and row["matrix_mode"] == "file" and not row.get("u_first")
    if row["strand"] and not strand_late:
        cmd += row["strand"].split()
    mode = row["matrix_mode"]
    if mode == "r":
        cmd += ["-r", "%d/%d" % (row["r_mat"], row["r_mis"])]
    elif mode == "file":
        cmd += ["-s", matrix_file]
    elif row["matrix"]:
        cmd += ["-s", row["matrix"]]
    if strand_late:
        cmd += row["strand"].split()
    if row["gapopen"] is not None:
        cmd += ["-f", "-%d" % row["gapopen"]]
    if row["gapext"] is not None:
        cmd += ["-g", "-%d" % row["gapext"]]
    if row["ecut"]:
        cmd += ["-E", repr(row["ecut"]) if isinstance(row["ecut"], float) else str(row["ecut"])]
    if row["range"]:
        cmd += ["-M", row["range"]]
    if row["dbsize"]:
        cmd += ["-Z", str(row["dbsize"])]
    cmd += ["-b", "100000", "-d", "40"]
    return cmd + [qf, lf]


def parse(out):
    d = {"block": [], "params_line": None, "list_header": None, "list_lines": [], "aln": [], "branch": "refused"}
    lines = out.split("\n")
    lib_i = next((i for i, ln in enumerate(lines) if ln.startswith("Library: ")), None)
    alg_i = next((i for i, ln in enumerate(lines) if ln.startswith("Algorithm: ")), None)
    if lib_i is None or alg_i is None:
        return d
    d["block"] = lines[lib_i + 1:alg_i]
    for i, ln in enumerate(lines):
        if ln.startswith("Parameters: ") and d["params_line"] is None:
            d["params_line"] = ln
        elif ln.startswith("The best scores are:") and d["list_header"] is None:
            d["list_header"] = ln
            j = i + 1
            while j < len(lines) and lines[j].strip():
                d["list_lines"].append(lines[j])
                j += 1
        elif ln.startswith(">>"):
            hdr = ln
            j = i + 1
            sc = []
            while j < len(lines) and not lines[j].startswith(">>") and len(sc) < 2:
                if re.match(r"^(rev-comp)? ?s-w opt:", lines[j]):
                    sc.append(lines[j])
                if lines[j].startswith("Smith-Waterman score:") and len(sc) and False:
                    break
                j += 1
                if j - i > 3 and sc:
                    break
            d["aln"].append([hdr, sc])
    t = "\n".join(d["block"])
    m = re.search(r"^Statistics: (.*)$", t, re.M)
    if not m:
        if "Statistics:" not in out and d["aln"] and ("rev-comp s-w opt" in out or " s-w opt:" in out):
            d["branch"] = "nostats"
        return d
    s = m.group(1)
    d["branch"] = ("mle2" if "MLE-2" in s else "mle_cen" if "MLE_cen" in s else "mle" if "MLE statistics" in s else "regression_i" if "Expectation_i" in s else "regression" if "Expectation_" in s
                   else "unscaled" if "Unscaled statistics" in s else "ag" if "Altschul/Gish" in s else "other")
    return d


def run_row(args):
    row, work, serial = args
    base_env = {"PATH": "/usr/bin:/bin", "LC_ALL": "C", "LD_PRELOAD": base.FAKETIME_LIB}
    usec = row["usec_requested"]
    qf, lf, mf = "q%d.fa" % serial, "l%d.fa" % serial, "m%d.mat" % serial
    with open(os.path.join(work, qf), "w") as f:
        f.write(">q\n" + row["query"] + "\n")
    with open(os.path.join(work, lf), "w") as f:
        lw = row.get("line_width") or 0
        for name, seq in row["library"]:
            if lw > 0 and len(seq) > lw:
                seq = "\n".join(seq[i:i + lw] for i in range(0, len(seq), lw))
            f.write(">" + name + "\n" + seq + "\n")
    if row["matrix_text"] is not None:
        with open(os.path.join(work, mf), "w") as f:
            f.write(row["matrix_text"])
    env = dict(base_env, FAKETIME="2026-01-01 00:00:00.%06d" % usec)
    seen = base.seen_usec(env)
    cmd = command(row, qf, lf, mf)
    big = row["k"] > 5000 or len(row["library"]) > 200 or row["set"] in ("j", "k")
    tmo = TIMEOUT * (6 if big else 1)

    def go(c, t=None):
        p = subprocess.run(c, env=env, capture_output=True, text=True, timeout=t or tmo, cwd=work, errors="replace")
        p.stdout = re.sub(r"(Scan time:|Display time:)\s+[0-9.]+", r"\1 <t>", p.stdout)
        return p

    out = dict(row, usec=seen, valgrind=None, matrix_name=mf if row["matrix_text"] is not None else None)

    def cleanup():
        for x in (qf, lf, mf):
            try:
                os.remove(os.path.join(work, x))
            except OSError:
                pass

    try:
        a, b = go(cmd), go(cmd)
    except subprocess.TimeoutExpired:
        z1 = cmd[:cmd.index("-z") + 1] + ["1"] + cmd[cmd.index("-z") + 2:]
        try:
            probe_run = go(z1, 120)
            out.update(branch="refused", status="timeout", warnings=[], cause_z1_stderr=[x for x in probe_run.stderr.split("\n") if x.strip()][:2], valgrind="skipped: the run does not end")
        except subprocess.TimeoutExpired:
            out.update(branch="refused", status="timeout", warnings=[], cause_z1_stderr=["z1 also times out"], valgrind="skipped: the run does not end")
        cleanup()
        return out
    ok = a.returncode == 0 and a.stdout == b.stdout and a.stderr == b.stderr and "Library: " in a.stdout and (("\nStatistics: " in a.stdout) or row["zflag"] < 0)
    sample = serial % VALGRIND_EVERY == 0 or (row["zflag"] > 20 and row["k"] <= 3)
    probe_ag = False
    if ok:
        pc = list(cmd)
        pc[pc.index("-z") + 1] = "3"
        pc[pc.index("-k") + 1] = "5"
        try:
            probe_ag = "Lambda: 0.000" in go(pc, 120).stdout
        except subprocess.TimeoutExpired:
            probe_ag = False
    out["ag_undefined"] = probe_ag
    vg_limit = 900
    if not ok or sample or probe_ag or "Lambda: 0.000" in a.stdout or "(karlin lambda)" in a.stderr or "Warning" in a.stderr:
        try:
            vg = go(["valgrind", "--error-exitcode=99", "-q"] + cmd, vg_limit)
            out["valgrind"] = "clean" if vg.returncode == 0 and vg.stdout == a.stdout else "exit %d: %s" % (vg.returncode, (vg.stderr.strip().splitlines() or [""])[0][:200])
        except subprocess.TimeoutExpired:
            out["valgrind"] = "timeout"
    if ok and not (out["valgrind"] or "").startswith("exit -"):
        out.update(parse(a.stdout))
        out["warnings"] = [x for x in a.stderr.split("\n") if x.strip()]
    else:
        out.update(branch="refused", status=a.returncode, warnings=[x for x in a.stderr.split("\n") if x.strip()][:3], differs=a.stdout != b.stdout)
    cleanup()
    return out


def main():
    out_path = sys.argv[1]
    if os.path.isabs(out_path) or out_path.startswith("~") or ".." in out_path.replace("\\", "/").split("/"):
        sys.exit("refused: the output path must be relative, without '..' and without '~'")
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 320
    r = random.Random(int(sys.argv[3]) if len(sys.argv) > 3 else 20261223)
    sets = sys.argv[4].split(",") if len(sys.argv) > 4 else ALL_SETS
    work = tempfile.mkdtemp(prefix="prss-lib-")
    jobs = []
    serial = 0
    for name in sets:
        for i in range(int(n * ROW_FACTOR.get(name, 1.0))):
            serial += 1
            jobs.append((make_row(name, i, r), work, serial))
    with Pool(3) as pool:
        result = pool.map(run_row, jobs, chunksize=2)
    import shutil
    shutil.rmtree(work, ignore_errors=True)
    shared = {}
    for row in result:
        if row.get("lib_name"):
            shared[row["lib_name"]] = row.pop("library")
    with gzip.open(out_path, "wt", encoding="utf-8") as f:
        if shared:
            f.write(json.dumps({"libraries": shared}, separators=(",", ":")) + "\n")
        for row in result:
            f.write(json.dumps(row, separators=(",", ":")) + "\n")
    import collections
    print(sorted(collections.Counter((x["set"], x["branch"]) for x in result).items()), file=sys.stderr)


if __name__ == "__main__":
    main()
