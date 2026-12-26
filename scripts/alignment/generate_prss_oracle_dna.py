#!/usr/bin/env python3
"""B09 WP114e2 (audit R15-14d2 / R15-14d3) oracle of the PRSS procedure of the FASTA package for NUCLEOTIDE sequences (`ssearch36 -n`) and for the statistics options `-z 6` and `-z 11 .. 26`, measured from the installed `ssearch36`
36.3.8i. Recipe of generate_prss_oracle.py / generate_prss_oracle_options.py: `-T 1` (one worker thread), libfaketime with a frozen clock WITH a fractional second, the microsecond reading measured by a probe, a minimal environment (PATH, LC_ALL,
LD_PRELOAD, FAKETIME), every row run TWICE and compared byte for byte after masking the CPU-time fields, valgrind on every ~100th row and on every row that differs, fails or uses an undefined parameter cell.
Sets (field `set`, 320 rows each):
  m   DNA scoring: the default +5/-4 matrix, `-r +match/-mismatch`, `-s` matrix files (4, 5, 17 symbols, permuted headers, asymmetric), gap pairs (-f / -g), both strands, the maximum-likelihood branch;
  s   strands and symbols: `-3` (forward only), `-i` (reverse complement only), `-U` (RNA: forward only, asymmetric matrix), `-3 -i`, IUPAC letters, U, lower case, `-` (N), characters the program skips or stops at;
  n   the unscaled-normal statistics (`-z 0`, libraries below 10 nt, narrow score ranges);
  a   the Altschul/Gish parameters (`-z 3`, `-k` 1 .. 9, constant sequences, every matrix class of the lookup, gap pairs inside / beyond the grid and without a cell);
  k   `-k` 10 .. 20 and above 1000 (two result entries per shuffle: the order of the saved buffers);
  z   `-z 1 .. 5` with the local shuffle window `-v`;
  x   protein matrices read as nucleotide matrices (`-n -s BL62`) and unusual `-r` values;
  p6  `-z 6` (MLE with composition), protein and DNA;
  p1  `-z 11 .. 16` (the library is shuffled inside the scan), protein and DNA;
  p2  `-z 21 .. 26`, protein and DNA;
  p3  `-z` 20 with a second flag `-z A,B`, 27 and above (31 and above print the line `Statistics E2:` and the column `E2()`), `-z A,B` / `-z "A B"` (second flag), `-z` below 0 (no statistics), protein and DNA.
Output: one JSON object per line, gzip: the inputs (set, id, kind, query, library, k, zflag, window, strand flags, `rna`, matrix mode / name / text, gap pair, nucleotide flag, E cut-off), `usec` (measured), `branch`
(`mle`, `mle2`, `unscaled`, `ag`, `refused`), `stats_line` (+ `stats_extra`), `params_line`, `list_lines`, `score_f` / `score_r` (the first alignment header of each strand), `warnings` (stderr lines), `valgrind` (clean / exit 99 = valgrind reports the use of uninitialised values, the output of the deterministic run is still recorded / exit -11 = invalid read: refused), `ag_undefined` (the Altschul/Gish cell of the scan stage is undefined).
The generator writes only into its own work directory; it REFUSES an output path that is absolute, starts with `~` or has a `..` component.
Usage: python3 scripts/alignment/generate_prss_oracle_dna.py OUT.jsonl.gz [rows_per_set=320] [seed=20261222] [sets=m,s,n,a,k,z,x,p6,p1,p2,p3]   (needs ssearch36, libfaketime, valgrind)"""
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

DNA = "ACGT"
IUPAC = "NRYMWSKDHVB"
COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "U": "A", "R": "Y", "Y": "R", "M": "K", "K": "M", "W": "W", "S": "S", "D": "H", "H": "D", "B": "V", "V": "B", "N": "N", "X": "X"}
VALGRIND_EVERY = 100
TIMEOUT = 20  # seconds: a run of the program that takes longer is recorded as `timeout` (a candidate hang, proven separately with a much longer limit); k > 5000 gets 6x
ZSETS = {"p6": [6], "p1": [11, 12, 13, 14, 15, 16, 11, 12, 14, 16, 10, 17, 18, 19], "p2": [21, 22, 23, 24, 25, 26, 21, 22, 24, 26, 20],
         "p3": [27, 28, 29, 30, 27, 28, 29, 30, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 0, 1, 2, 4, 5, 6, 10, 11, 12, 14, 16, 21, 22, 24, 26, 13, 23, 3, 7, 8, 9, 17, 18, 19, -1, -1, -2, -9, -1, -2, -3,
                31, 32, 33, 34, 35, 36, 37, 38, 39, 31, 33, 36, 41, 42, 46, 52, 56, 60, 63, 66, 70, 76, 80, 86, 90, 96, 99, 100, 126, 31, 32, 34, 36, 33, 35]}
ALL_SETS = ["m", "s", "n", "a", "k", "z", "x", "p6", "p1", "p2", "p3"]
ROW_FACTOR = {"p3": 1.4, "p6": 2.0, "p2": 1.3, "p1": 1.2, "x": 1.5, "m": 1.15, "n": 1.15, "a": 1.2, "s": 1.05, "z": 1.05}


def rd(r, n, w=None):
    return "".join(r.choices(DNA, weights=w, k=n))


def rc(s):
    return "".join(COMP.get(c, "N") for c in reversed(s.upper()))


def mutate(r, s, p):
    out = []
    for c in s:
        x = r.random()
        if x < p * 0.8:
            out.append(r.choice(DNA))
        elif x < p * 0.9:
            continue
        elif x < p:
            out.append(c + rd(r, r.randint(1, 3)))
        else:
            out.append(c)
    return "".join(out)


def make_pair(r, kind):
    if kind == "related":
        core = rd(r, r.randint(20, 150))
        q = rd(r, r.randint(0, 100)) + core + rd(r, r.randint(0, 100))
        lib = rd(r, r.randint(0, 150)) + mutate(r, core, r.choice([0.05, 0.15, 0.3])) + rd(r, r.randint(0, 150))
    elif kind == "related_rc":
        core = rd(r, r.randint(20, 150))
        q = rd(r, r.randint(0, 100)) + core + rd(r, r.randint(0, 100))
        lib = rd(r, r.randint(0, 150)) + rc(mutate(r, core, r.choice([0.0, 0.05, 0.15, 0.3]))) + rd(r, r.randint(0, 150))
    elif kind == "unrelated":
        q, lib = rd(r, r.randint(12, 300)), rd(r, r.randint(10, 500))
    elif kind == "skewed":
        w = [r.choice([1, 3, 6, 10]) for _ in DNA]
        q, lib = rd(r, r.randint(30, 250), w), rd(r, r.randint(30, 400), [r.choice([1, 3, 6, 10]) for _ in DNA] if r.random() < 0.5 else w)
    elif kind == "repeat":
        unit = rd(r, r.randint(1, 4))
        q, lib = unit * r.randint(8, 30), unit * r.randint(8, 40)
    elif kind == "lowcomp":
        q = "".join(r.choice(["A", "T"]) if r.random() < 0.9 else r.choice(DNA) for _ in range(r.randint(30, 200)))
        lib = "".join(r.choice(["A", "T"]) if r.random() < 0.9 else r.choice(DNA) for _ in range(r.randint(30, 300)))
    else:  # tiny
        q, lib = rd(r, r.randint(10, 60)), rd(r, r.randint(3, 9))
    return q, lib


def sprinkle(r, s, letters, rate):
    """Replaces residues by other letters (IUPAC, U, lower case, characters the program skips)."""
    out = []
    for c in s:
        if r.random() < rate:
            out.append(r.choice(letters))
        else:
            out.append(c)
    return "".join(out)


def matrix_text(r, kind):
    """A nucleotide matrix file for `-s`: returns (text, description)."""
    def sym_rows(letters, val):
        head = "   " + "  ".join(letters)
        rows = [a + " " + " ".join("%3d" % val(a, b) for b in letters) for a in letters]
        return "# generated\n" + head + "\n" + "\n".join(rows) + "\n"

    m = r.randint(1, 9)
    v = -r.randint(1, 8)
    t = -r.randint(1, 8)
    ts = {frozenset("AG"), frozenset("CT")}
    if kind == "acgt":
        return sym_rows("ACGT", lambda a, b: m if a == b else (t if frozenset(a + b) in ts else v))
    if kind == "perm":
        letters = r.sample("ACGT", 4)
        return sym_rows(letters, lambda a, b: m if a == b else (t if frozenset(a + b) in ts else v))
    if kind == "acgtn":
        nv = r.choice([0, -1, -2, 1])
        return sym_rows("ACGTN", lambda a, b: nv if "N" in (a, b) else (m if a == b else (t if frozenset(a + b) in ts else v)))
    if kind == "acgtu":
        return sym_rows("ACGTU", lambda a, b: m if (a == b or {a, b} == {"T", "U"}) else (t if frozenset(a.replace("U", "T") + b.replace("U", "T")) in ts else v))
    if kind == "asym":
        tbl = {(a, b): (m if a == b else r.randint(-8, -1)) for a in DNA for b in DNA}
        return sym_rows("ACGT", lambda a, b: tbl[(a, b)])
    # full: 17 symbols like the program's own table in structure (values drawn)
    letters = "ACGTURYMWSKDHVBNX"
    base_t = {"A": "A", "C": "C", "G": "G", "T": "T", "U": "T"}
    ambig = {"R": "AG", "Y": "CT", "M": "AC", "W": "AT", "S": "CG", "K": "GT", "D": "AGT", "H": "ACT", "V": "ACG", "B": "CGT"}

    def val(a, b):
        if a in "NX" or b in "NX":
            return -1
        ca = base_t.get(a) or ambig[a]
        cb = base_t.get(b) or ambig[b]
        if a in base_t and b in base_t:
            return m if base_t[a] == base_t[b] else v
        share = len(set(ca) & set(cb)) / max(len(ca), len(cb))
        return int(round(v + (m - v) * share * 0.6))
    return sym_rows(letters, val)


def gap_pair(r, dna):
    if dna:
        return r.choice([(12, 4), (10, 2), (8, 4), (16, 4), (12, 2), (6, 2), (20, 5), (5, 1), (14, 3)])
    matrix = r.choice(base.MATRICES)
    return r.choice(base.GAPS.get(matrix, base.DEFAULT_GAPS))


def make_row(set_name, i, r, n):
    row = {"set": set_name, "id": i, "dna": True, "strand": "", "rna": False, "matrix_mode": "default", "r_mat": None, "r_mis": None, "matrix_text": None, "matrix": None,
           "gapopen": None, "gapext": None, "zflag": 1, "zflag2": None, "zform": ",", "window": 0, "k": 500, "ecut": None, "usec_requested": r.randint(0, 999999)}
    dna_kinds = ["related", "related", "related_rc", "related_rc", "unrelated", "skewed", "repeat", "lowcomp", "tiny"]
    kind = r.choice(dna_kinds)
    if set_name in ("p6", "p1", "p2", "p3"):
        row["dna"] = r.random() < 0.5
        if row["dna"]:
            row["zflag"] = r.choice(ZSETS[set_name])
        else:
            kind = r.choice(["related", "unrelated", "skewed", "repeat", "tiny"])
            row["zflag"] = r.choice(ZSETS[set_name])
        if set_name == "p6" and r.random() < 0.15:
            row["zflag"] = r.choice([0, 1, 2])  # control rows around z 6
        if set_name == "p3" and r.random() < 0.55:
            # -z A,B / -z "A B": the second flag (used for A = 20 and A >= 30; outside 1 .. 6 the program takes 2)
            row["zflag2"] = r.choice([1, 2, 3, 4, 5, 6, 6, 5, 0, 7, 9, -1, 12])
            row["zform"] = r.choice([",", " "])
    if row["dna"]:
        q, lib = make_pair(r, kind)
    else:
        q, lib = base.make_pair(r, kind)
        row["matrix"] = r.choice(base.MATRICES)
        row["gapopen"], row["gapext"] = gap_pair(r, False)
    row["kind"] = kind
    row["k"] = r.choice([500, 500, 500, 100, 250, 200, 300, 400, 1000, 84, 83, 85, 101, 333, 51, 50, 20, 15, 10, 11])
    if set_name == "m":
        mode = r.choice(["default", "default", "r", "r", "file", "file"])
        row["matrix_mode"] = mode
        if mode == "r":
            row["r_mat"] = r.randint(1, 10)
            row["r_mis"] = -r.randint(1, 10)
            if r.random() < 0.3:
                row["r_mat"], row["r_mis"] = r.choice([(3, -2), (1, -3), (5, -4), (2, -3), (4, -5), (1, -1), (2, -1)])
        elif mode == "file":
            row["matrix_text"] = matrix_text(r, r.choice(["acgt", "acgt", "perm", "acgtn", "acgtu", "full", "full", "asym"]))
        if r.random() < 0.55:
            row["gapopen"], row["gapext"] = gap_pair(r, True)
        row["ecut"] = r.choice([None, None, 1000])
    elif set_name == "s":
        row["strand"] = r.choice(["", "-3", "-i", "-3 -i", "-U", "-U -i", "-U -3"])
        row["rna"] = "-U" in row["strand"]
        letters = r.choice([IUPAC, IUPAC + "U", "acgtn", "acgtu", "NNNN", "U", "-", "RYKM", "PQX", "XXPQ", "pqx"])
        rate = r.choice([0.0, 0.02, 0.05, 0.15, 0.3])
        q = sprinkle(r, q, letters, rate) if r.random() < 0.7 else q
        lib = sprinkle(r, lib, letters, rate)
        if r.random() < 0.2:
            lib = lib.lower()
        if r.random() < 0.15:  # characters the reader skips, and the ones it stops at
            lib = sprinkle(r, lib, r.choice(["E.F ", "123", "-", "Z*"]), 0.03)
        if r.random() < 0.3:
            row["matrix_mode"] = r.choice(["r", "default"])
            if row["matrix_mode"] == "r":
                row["r_mat"], row["r_mis"] = r.randint(1, 8), -r.randint(1, 8)
        row["ecut"] = r.choice([None, 1000])
    elif set_name == "n":
        if r.random() < 0.7:
            kind = r.choice(["tiny", "tiny", "unrelated", "repeat", "lowcomp", "short"])
            if kind == "short":
                q, lib = rd(r, r.randint(10, 80)), rd(r, r.randint(10, 14))
            else:
                q, lib = make_pair(r, kind)
        row["kind"] = kind
        row["zflag"] = r.choice([0, 0, 0, 1, 4, 5, 7, 8, 9])
        row["k"] = r.choice([500, 500, 100, 250, 1000, 84, 83, 85, 200, 101, 333, 10, 11, 20, 50])
        row["strand"] = r.choice(["", "", "-3", "-i", "-U", "-U -i"])
        row["rna"] = "-U" in row["strand"]
        if r.random() < 0.35:
            row["matrix_mode"] = "r"
            row["r_mat"], row["r_mis"] = r.randint(1, 8), -r.randint(1, 8)
        row["ecut"] = r.choice([None, 1000])
    elif set_name == "a":
        kind = r.choice(["tiny", "unrelated", "related", "const", "const", "skewed", "related_rc"])
        row["kind"] = kind
        if kind == "const":
            c = r.choice(DNA)
            q, lib = c * r.randint(10, 40), c * r.randint(10, 60)
            row["zflag"], row["k"] = r.choice([0, 1, 2, 4, 5]), r.choice([500, 100, 250, 12, 10])
        else:
            q, lib = make_pair(r, kind)
            row["zflag"], row["k"] = r.choice([3, 3, 1, 0, 2]), r.choice([1, 2, 3, 5, 7, 8, 9, 500, 100])
            if row["zflag"] != 3 and row["k"] >= 10:
                row["k"] = r.choice([1, 2, 3, 4, 5, 6, 7, 8, 9])
        mode = r.choice(["default", "r", "file", "file"])
        row["matrix_mode"] = mode
        if mode == "r":
            row["r_mat"], row["r_mis"] = r.choice([(5, -4), (3, -2), (1, -3), (2, -3), (4, -5), (1, -1), (2, -2), (6, -5), (1, -2), (9, -4)])
        elif mode == "file":
            row["matrix_text"] = matrix_text(r, r.choice(["acgt", "acgt", "acgtn", "full", "perm"]))
            # a matrix with the extremes of the lookup classes
            if r.random() < 0.5:
                a, b = r.choice([(5, -4), (3, -2), (1, -3), (4, -3), (2, -1)])
                row["matrix_text"] = "   A  C  G  T\n" + "\n".join(x + " " + " ".join("%3d" % (a if x == y else b) for y in DNA) for x in DNA) + "\n"
        pick = r.random()
        if pick < 0.12:
            row["gapopen"], row["gapext"] = r.randint(0, 12), r.randint(0, 4)
        elif pick < 0.45:
            row["gapopen"], row["gapext"] = r.randint(0, 40), r.randint(0, 20)
        elif pick < 0.6:
            row["gapopen"], row["gapext"] = r.randint(41, 80), r.randint(0, 30)
        elif pick < 0.8:
            row["gapopen"], row["gapext"] = gap_pair(r, True)
        row["strand"] = r.choice(["", "", "-3", "-i"])
    elif set_name == "k":
        kind = r.choice(["related", "unrelated", "skewed", "related_rc"])
        q, lib = make_pair(r, kind)
        q, lib = q[:50], lib[:70]
        row["kind"] = kind
        row["zflag"] = 1
        row["k"] = r.choice([int(10 ** r.uniform(3.0, 4.0)) for _ in range(6)] + [r.randint(1001, 1300)] * 3 + [r.randint(10, 20)] * 2 + [r.randint(30000, 60000)])
        row["strand"] = r.choice(["", "", "-3", "-i", "-U", "-U -i"])
        row["rna"] = "-U" in row["strand"]
    elif set_name == "z":
        row["zflag"] = r.choice([1, 2, 4, 5, 1])
        row["window"] = r.choice([0, 0, 3, 5, 8, 10, 15, 20, 30, 60])
        row["k"] = r.choice([500, 100, 250, 1000, 333, 51])
        row["strand"] = r.choice(["", "", "-3", "-i"])
        if r.random() < 0.3:
            row["matrix_mode"] = "r"
            row["r_mat"], row["r_mis"] = r.randint(1, 8), -r.randint(1, 8)
    elif set_name == "x":
        row["kind"] = kind
        sel = r.random()
        if sel < 0.65:
            row["matrix_mode"] = "protein"
            row["matrix"] = r.choice(base.MATRICES)
            # -n -s NAME keeps the DNA gap costs 12/4 (measured: the gap costs of the protein matrix are not taken); half of the rows give no gap costs, a quarter only one of them
            g = r.random()
            if g < 0.5:
                row["gapopen"] = row["gapext"] = None
            else:
                row["gapopen"], row["gapext"] = gap_pair(r, True) if r.random() < 0.7 else gap_pair(r, False)
            row["zflag"] = r.choice([1, 1, 3, 0, 2])
        else:
            row["matrix_mode"] = "r"
            row["r_mat"], row["r_mis"] = r.choice([(0, -1), (1, 0), (5, 0), (0, 0), (50, -40), (100, -1), (1, -100), (7, -1), (3, -1), (9, -1), (-1, -4), (5, 4), (20, -15), (127, -127), (255, -1), (300, -300)])
            row["zflag"] = r.choice([1, 3, 0])
        row["k"] = r.choice([500, 100, 250, 20, 9])
        row["strand"] = r.choice(["", "", "-3"])
    else:  # p6 / p1 / p2 / p3
        row["strand"] = r.choice(["", "", "", "-3", "-i"]) if row["dna"] else ""
        row["window"] = r.choice([0, 0, 0, 0, 5, 20])
        if row["dna"] and r.random() < 0.3:
            row["matrix_mode"] = "r"
            row["r_mat"], row["r_mis"] = r.randint(1, 8), -r.randint(1, 8)
        if set_name in ("p1", "p6", "p3") and r.random() < 0.35:
            row["k"] = r.choice([100, 250, 50, 20, 12, 10, 9, 5, 3, 2, 1] if set_name == "p3" else [100, 250, 50, 20, 12, 10, 9, 5])
        if set_name in ("p2", "p3") and r.random() < 0.15:
            row["k"] = r.choice([1, 2, 3, 5, 9])
    if row["dna"] and set_name not in ("s",) and r.random() < 0.10:
        # X in the query: the reverse complement of X is the program's code 0 (see FastaNucleotideScoring); lowercase and uppercase
        qq = list(q)
        for _ in range(r.randint(1, 3)):
            qq[r.randrange(len(qq))] = r.choice("Xx")
        q = "".join(qq)
    if row["dna"] and row["gapopen"] is not None and r.random() < 0.12:
        # only one of the two gap costs on the command line: the other keeps the default of the matrix class (12 / 4)
        if r.random() < 0.5:
            row["gapopen"] = None
        else:
            row["gapext"] = None
    row["query"], row["library"] = q, lib
    row["ecut"] = row["ecut"] if row["ecut"] else (r.choice([None, None, 1000]) if set_name in ("p6", "p1", "p2", "p3") else None)
    return row


def command(row, qf, lf, matrix_file):
    cmd = ["/usr/bin/ssearch36", "-T", "1", "-q"]
    if row["dna"]:
        cmd += ["-n"]
    zarg = str(row["zflag"]) if row.get("zflag2") is None else "%d%s%d" % (row["zflag"], row["zform"], row["zflag2"])
    cmd += ["-k", str(row["k"]), "-z", zarg]
    if row["window"]:
        cmd += ["-v", str(row["window"])]
    if row["strand"]:
        cmd += row["strand"].split()
    mode = row["matrix_mode"]
    if mode == "r":
        cmd += ["-r", "%d/%d" % (row["r_mat"], row["r_mis"])]
    elif mode == "file":
        cmd += ["-s", matrix_file]
    elif mode == "protein" or (not row["dna"] and row["matrix"]):
        cmd += ["-s", row["matrix"]]
    if row["gapopen"] is not None:
        cmd += ["-f", "-%d" % row["gapopen"]]
    if row["gapext"] is not None:
        cmd += ["-g", "-%d" % row["gapext"]]
    if row["ecut"]:
        cmd += ["-E", str(row["ecut"])]
    return cmd + [qf, lf]


def parse(out):
    d = {"stats_line": None, "stats_extra": [], "params_line": None, "list_lines": [], "score_f": None, "score_r": None, "branch": "refused"}
    lines = out.split("\n")
    for i, ln in enumerate(lines):
        if ln.startswith("Statistics: ") and d["stats_line"] is None:
            d["stats_line"] = ln
            j = i + 1
            while j < len(lines) and not lines[j].startswith(" statistics "):
                d["stats_extra"].append(lines[j])
                j += 1
        elif ln.startswith("Parameters: ") and d["params_line"] is None:
            d["params_line"] = ln
        elif ln.startswith("The best scores are:"):
            j = i + 1
            while j < len(lines) and lines[j].strip():
                d["list_lines"].append(lines[j])
                j += 1
        elif ln.startswith(" s-w opt:") and d["score_f"] is None:
            d["score_f"] = ln
        elif ln.startswith("rev-comp s-w opt:") and d["score_r"] is None:
            d["score_r"] = ln
    t = d["stats_line"] or ""
    d["branch"] = ("mle2" if "MLE-2" in t else "mle" if "MLE statistics" in t else "unscaled" if "Unscaled statistics" in t else "ag" if "Altschul/Gish" in t else "other") if t else "refused"
    if not t and (d["score_f"] is not None or d["score_r"] is not None) and "Statistics: " not in out:
        d["branch"] = "nostats"   # -z below 0: the program computes no statistics
    return d


def run_row(args):
    row, work, serial = args
    base_env = {"PATH": "/usr/bin:/bin", "LC_ALL": "C", "LD_PRELOAD": base.FAKETIME_LIB}
    usec = row["usec_requested"]
    qf, lf = "q%d.fa" % serial, "l%d.fa" % serial
    mf = "m%d.mat" % serial
    open(os.path.join(work, qf), "w").write(">q\n" + row["query"] + "\n")
    open(os.path.join(work, lf), "w").write(">l\n" + row["library"] + "\n")
    if row["matrix_text"] is not None:
        open(os.path.join(work, mf), "w").write(row["matrix_text"])
    env = dict(base_env, FAKETIME="2026-01-01 00:00:00.%06d" % usec)
    seen = base.seen_usec(env)
    cmd = command(row, qf, lf, mf)
    pr = {"cwd": work}

    def go(c, t=None):
        p = subprocess.run(c, env=env, capture_output=True, text=True, timeout=t or (TIMEOUT * (6 if row["k"] > 5000 else 1)), cwd=work)
        p.stdout = re.sub(r"(Scan time:|Display time:)\s+[0-9.]+", r"\1 <t>", p.stdout)
        return p
    out = dict(row, usec=seen, valgrind=None, matrix_name=mf if row["matrix_text"] is not None else None)
    try:
        a, b = go(cmd), go(cmd)
    except subprocess.TimeoutExpired:
        # the cause of the endless run: the same call with the plain maximum-likelihood statistics (-z 1) shows whether the Karlin-Altschul lambda of the matrix is undefined
        z1 = cmd[:cmd.index("-z") + 1] + ["1"] + cmd[cmd.index("-z") + 2:]
        try:
            probe_run = go(z1, 60)
            out.update(branch="refused", status="timeout", warnings=[], cause_z1_stderr=[x for x in probe_run.stderr.split("\n") if x.strip()][:2], valgrind="skipped: the run does not end")
        except subprocess.TimeoutExpired:
            out.update(branch="refused", status="timeout", warnings=[], cause_z1_stderr=["z1 also times out"], valgrind="skipped: the run does not end")
        for x in (qf, lf, mf):
            try:
                os.remove(os.path.join(work, x))
            except OSError:
                pass
        return out
    ok = a.returncode == 0 and a.stdout == b.stdout and a.stderr == b.stderr and ("\nStatistics: " in a.stdout or (row["zflag"] < 0 and "s-w opt:" in a.stdout))
    sample = serial % VALGRIND_EVERY == 0 or (row["zflag"] > 20 and row["k"] <= 3)   # -z 21 .. 26 with very few shuffles: the program reads behind an array (valgrind)
    # the Altschul/Gish parameters of the scan stage (one score) are computed for every search: a gap pair without a table entry prints 0.000 in the same call with -z 3 -k 5 (cheap probe), and valgrind then tells whether the run reads
    # uninitialised values; the same for the Karlin parameters of the matrix (stderr message)
    probe_ag = False
    if ok and "-z" in cmd:
        pc = list(cmd)
        pc[pc.index("-z") + 1] = "3"
        pc[pc.index("-k") + 1] = "5"
        try:
            probe_ag = "Lambda: 0.000" in go(pc, 60).stdout
        except subprocess.TimeoutExpired:
            probe_ag = False
    out["ag_undefined"] = probe_ag
    if not ok or sample or probe_ag or "Lambda: 0.000" in a.stdout or "(karlin lambda)" in a.stderr:
        try:
            vg = go(["valgrind", "--error-exitcode=99", "-q"] + cmd)
            out["valgrind"] = "clean" if vg.returncode == 0 and vg.stdout == a.stdout else "exit %d: %s" % (vg.returncode, (vg.stderr.strip().splitlines() or [""])[0][:200])
        except subprocess.TimeoutExpired:
            out["valgrind"] = "timeout"
    if ok and not (out["valgrind"] or "").startswith("exit -"):
        # the output of a deterministic run is recorded also when valgrind reports the use of uninitialised values (valgrind field): the port must reproduce it where the value does not reach the output and refuse where it does
        out.update(parse(a.stdout))
        out["warnings"] = [x for x in a.stderr.split("\n") if x.strip()]
    else:
        out.update(branch="refused", status=a.returncode, warnings=[x for x in a.stderr.split("\n") if x.strip()][:3], differs=a.stdout != b.stdout)
    for x in (qf, lf, mf):
        try:
            os.remove(os.path.join(work, x))
        except OSError:
            pass
    return out


def main():
    out_path = sys.argv[1]
    if os.path.isabs(out_path) or out_path.startswith("~") or ".." in out_path.replace("\\", "/").split("/"):
        sys.exit("refused: the output path must be relative, without '..' and without '~'")
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 320
    r = random.Random(int(sys.argv[3]) if len(sys.argv) > 3 else 20261222)
    sets = sys.argv[4].split(",") if len(sys.argv) > 4 else ALL_SETS
    work = tempfile.mkdtemp(prefix="prss-dna-")
    jobs = []
    serial = 0
    for name in sets:
        for i in range(int(n * ROW_FACTOR.get(name, 1.0))):   # rows the program cannot measure (it never ends, crashes or stops with a fatal error) are recorded as refused: the factors keep >= n measured rows per set
            serial += 1
            jobs.append((make_row(name, i, r, n), work, serial))
    with Pool(3) as pool:
        result = pool.map(run_row, jobs, chunksize=2)
    import shutil
    shutil.rmtree(work, ignore_errors=True)
    with gzip.open(out_path, "wt", encoding="utf-8") as f:
        for row in result:
            f.write(json.dumps(row, separators=(",", ":")) + "\n")
    import collections
    print(sorted(collections.Counter((x["set"], x["branch"]) for x in result).items()), file=sys.stderr)


if __name__ == "__main__":
    main()
