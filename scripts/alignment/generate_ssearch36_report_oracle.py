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
B09 WP114n adds the sets o1 (HTML `-m 6`, lav `-m 11`, BLAST `-m B` / `-m BB`), o2 (output files of `-O` and `-m F`), z6 (`-z 6` reports with the E1_to_s warnings), f1 (library formats GenBank / EMBL / PIR / GCG / NBRF, the type suffix and the
`file:start-stop` subsets of query and library) and x1 (protein matrix files, matrix names with offsets and `-MS`, a missing matrix file, `-r` on a protein query); a row may name its files by `q_arg` / `l_arg`, carries the files the program wrote in `out_files`, and
a non-zero but deterministic exit (rc 1 of validate_params) is a measured row (`rc` is compared too).
B09 WP114o adds the sets s1 / s2 (`-S`: lower-case residues, the extended alphabets, hyphens, protein / nucleotide), w1 (two outputs naming one file: `-O f` with `-m "F6 f"`, two `-m F` with one name) and b1 (a library subset
`l.fa:start-stop` that starts behind the end of a sequence: negative lengths in the chain buffer, the bytes of the next header in the scanned sequence, the unsigned database length). The new sets run with the CPU-time shim
`times_zero.c` (every printed CPU time is 0.000; compiled at generation time, loaded before libfaketime) and b1 runs valgrind on every row (the rows on which the program reads uninitialised or foreign memory are the proof of the refusals).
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
ALL_SETS = ["p1", "p2", "p3", "n1", "n2", "m1", "l1", "l2", "o1", "o2", "z6", "f1", "x1", "s1", "s2", "w1", "b1"]
SHIM_SETS = {"s1", "s2", "w1", "b1"}   # WP114o: the runs of these sets use times_zero.so
VALGRIND_ALL = {"b1"}
SHIM = {"lib": None}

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
    "o1": dict(nt=0.3, n=[1, 2, 3, 5, 8], lens=[100, 200, 350], rel=0.6, styles=["plain", "plain", "sp", "long"]),
    "o2": dict(nt=0.3, n=[1, 2, 3, 5, 8], lens=[100, 200, 350], rel=0.6, styles=["plain", "plain", "sp"]),
    "z6": dict(nt=0.15, n=[1, 2, 3, 5, 8, 12, 25], lens=[60, 150, 400, 900], rel=0.6, styles=["plain", "plain", "sp"]),
    "f1": dict(nt=0.4, n=[1, 2, 3, 5, 8, 12], lens=[60, 150, 300, 600], rel=0.55, styles=["plain", "plain", "sp"]),
    "x1": dict(nt=0.0, n=[1, 2, 3, 5, 8, 12], lens=[100, 200, 350], rel=0.6, styles=["plain", "plain", "sp"]),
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

# ---- B09 WP114n: library formats, output files, matrix files ----
def record_list(text):
    out = []
    for rec in text.split(">")[1:]:
        lines = rec.split("\n")
        out.append((lines[0], "".join(lines[1:])))
    return out


def lib_genbank(r, entries, nt):
    out = []
    flavor = r.choice([0, 0, 0, 0, 1, 2])
    lower = r.random() < 0.8
    for i, (title, s) in enumerate(entries):
        out.append("LOCUS       %-10s %6d %s    %s     linear   SYN 01-JAN-2026" % ("LOC%d" % i, len(s), "bp" if nt else "aa", "DNA" if nt else "PRT"))
        out.append("DEFINITION  %s." % title)
        if flavor != 1:
            out.append("ACCESSION   AB%06d" % (i + 1))
        if flavor != 2:
            out.append("VERSION     AB%06d.%d  GI:%d" % (i + 1, 1 + i % 3, 1000 + i) if r.random() < 0.7 else "VERSION     AB%06d.1" % (i + 1))
        out += ["KEYWORDS    .", "ORIGIN      "]
        body = s.lower() if lower else s
        for k in range(0, len(body), 60):
            chunk = body[k:k + 60]
            out.append("%9d %s" % (k + 1, " ".join(chunk[j:j + 10] for j in range(0, len(chunk), 10))))
        out.append("//")
    return "\n".join(out) + "\n"


def lib_pir(r, entries, nt):
    out = []
    for i, (title, s) in enumerate(entries):
        out += ["ENTRY           %-12s#type complete" % ("P%05d" % i if r.random() < 0.6 else "LONGID%d" % (1000 + i)), "TITLE           %s" % title, "ORGANISM        #formal_name Homo sapiens", "SEQUENCE",
                "                  5        10        15        20        25        30"]
        for k in range(0, len(s), 30):
            out.append("%7d %s" % (k + 1, " ".join(s[k:k + 30])))
        out.append("///")
    return "\n".join(out) + "\n"


def lib_embl(r, entries, nt):
    out = []
    for i, (title, s) in enumerate(entries):
        out += ["ID   EMB%d      standard; %s; HUM; %d BP." % (i, "DNA" if nt else "PRT", len(s)), "XX", "DE   %s" % title, "XX", "SQ   Sequence %d BP; 1 A; 2 C; 3 G; 4 T; 0 other;" % len(s)]
        low = s.lower()
        for k in range(0, len(low), 60):
            chunk = low[k:k + 60]
            out.append(("     " + " ".join(chunk[j:j + 10] for j in range(0, len(chunk), 10))).ljust(71) + "%9d" % min(k + 60, len(low)))
        out.append("//")
    return "\n".join(out) + "\n"


def lib_vms(r, entries, nt):
    out = []
    for i, (title, s) in enumerate(entries):
        out += [">%s;ID%d" % ("DL" if nt else "P1", i), title] + [s[k:k + 40] for k in range(0, len(s), 40)]
    return "\n".join(out) + "\n"


def lib_gcg(r, entries, nt):
    return "".join(">>>>GCG%d  01/01/26  1  0  %d\n%s\n%s\n" % (i, len(s), title, s) for i, (title, s) in enumerate(entries))


LIB_WRITERS = {1: lib_genbank, 2: lib_pir, 3: lib_embl, 5: lib_vms, 6: lib_gcg}

# the buffer-and-letter lines of a synthetic protein matrix file: similar residues score high, the diagonal 4 .. 11 (a generated matrix, not a published one)
GROUPS = ["ILVM", "FYW", "KRH", "DE", "NQ", "ST", "AG", "CP"]


def protein_matrix_file(r, extended=True):
    letters = list("ARNDCQEGHILKMFPSTWYV")
    if extended and r.random() < 0.85:
        letters += ["B", "Z", "X"]
    if r.random() < 0.25:
        letters.append("*")
    if r.random() < 0.2:
        r.shuffle(letters)
    if extended and r.random() < 0.12 and "X" in letters:
        letters.remove("X")
    diag = {c: r.randint(4, 11) for c in letters}
    group = {c: i for i, g in enumerate(GROUPS) for c in g}

    def val(a, b):
        if a == "*" or b == "*":
            return 1 if a == b else -4
        if a == b:
            return diag[a]
        if a in "BZX" or b in "BZX":
            return -1
        if group.get(a, -1) == group.get(b, -2):
            return r.choice([1, 2])
        return -r.randint(1, 4)
    table = {}
    for i, a in enumerate(letters):
        for b in letters[i:]:
            table[a, b] = table[b, a] = val(a, b)
    sep = r.choice([" ", "  ", "\t"])
    lines = ["# generated protein matrix %d" % r.randint(0, 999)] if r.random() < 0.4 else []
    header = sep.join(letters)
    lines.append("   " + header if r.random() < 0.5 else header)
    for a in letters:
        lines.append(sep.join([a] + ["%d" % table[a, b] for b in letters]))
    return "\n".join(lines) + "\n"


OUTPUT_FILE_OPTS = [["-O", "o1.txt"], ["-O", "o1.txt", "-m", "9c"], ["-O", "o1.txt", "-m", "6"], ["-m", "F9 f1.txt"], ["-m", "F6 f1.txt"], ["-m", "F11 f1.txt"], ["-m", "FB f1.txt"], ["-m", "FBB f1.txt"], ["-m", "F10 f1.txt"],
                    ["-m", "F8 f1.txt"], ["-m", "F8C f1.txt"], ["-m", "F9c f1.txt"], ["-m", "F0 f1.txt"], ["-m", "F2 f1.txt"], ["-m", "9c", "-m", "F6 f1.txt"], ["-m", "6", "-m", "F9c f1.txt"], ["-m", "F9c f1.txt", "-m", "F6 f2.txt"],
                    ["-m", "F6=f1.txt"], ["-O", "o1.txt", "-m", "F9 f1.txt"], ["-O", "o1.txt", "-m", "F6 f1.txt", "-m", "F11 f2.txt"], ["-m", "F6 f1.txt", "-O", "o1.txt"], ["-b", "0", "-m", "F9 f1.txt"], ["-E", "1e-30", "-m", "F9 f1.txt"],
                    ["-E", "1e-30", "-O", "o1.txt"], ["-E", "1e-30", "-m", "F9c f1.txt"], ["-H", "-m", "F9 f1.txt"], ["-H", "-O", "o1.txt"], ["-m", "F"], ["-m", "F9"], ["-O", "o1.txt", "-m", "8C"], ["-m", "F9c f1.txt", "-m", "B"]]
HTML_LAV_BLAST = [["-m", "6"], ["-m", "11"], ["-m", "B"], ["-m", "BB"], ["-m", "6", "-H"], ["-m", "9", "-m", "6"], ["-m", "6", "-m", "9c"], ["-m", "9c", "-m", "6"], ["-m", "6", "-m", "9C"], ["-m", "6", "-m", "9B"], ["-m", "B", "-d", "3"],
                  ["-m", "11", "-b", "3"], ["-m", "6", "-d", "2"], ["-m", "BB", "-d", "2"], ["-m", "6", "-z", "-1"], ["-m", "BB", "-z", "-1"], ["-m", "B", "-z", "-1"], ["-m", "11", "-z", "-1"], ["-m", "6", "-w", "80"], ["-m", "B", "-w", "50"],
                  ["-m", "BB", "-w", "50"], ["-m", "11", "-w", "50"], ["-m", "6", "-a"], ["-m", "B", "-a"], ["-m", "11", "-a"], ["-m", "6", "-L"], ["-m", "B", "-L"], ["-m", "11", "-L"], ["-m", "BB", "-L"], ["-E", "1e-30", "-m", "6"],
                  ["-E", "1e-30", "-m", "B"], ["-E", "1e-30", "-m", "BB"], ["-E", "1e-30", "-m", "11"], ["-m", "BB", "-E", "100"], ["-m", "11", "-E", "100"], ["-m", "6", "-E", "100"], ["-m", "11", "-d", "1"], ["-m", "B", "-b", "2"]]
Z6_OPTS = [[], [], ["-m", "9c"], ["-m", "9"], ["-m", "10"], ["-m", "0"], ["-m", "BB"], ["-m", "8C"], ["-m", "6"], ["-m", "11"], ["-m", "B"], ["-m", "9B"], ["-E", "100"], ["-E", "1000"], ["-E", "0.001"], ["-b", "3"], ["-d", "3"], ["-k", "100"], ["-N", "300"],
           ["-s", "BL62"], ["-s", "P250"], ["-s", "VT120"], ["-s", "MD40"], ["-s", "VT10"], ["-s", "BL80"], ["-f", "-12", "-g", "-3"], ["-M", "100-400"], ["-w", "80"], ["-a"], ["-H"], ["-L"], ["-Z", "1000"], ["-z", "21"]]
SUBSET_FORMS = ["%d", "%d-%d", "-%d", "%d-", "%d-%d"]
X1_NAMES = ["BL50", "BL62", "BL80", "P250", "OPT5", "VT200", "VT160", "P120", "VT120", "VT80", "MD40", "VT40", "MD20", "VT20", "MD10", "VT10", "M10", "P20", "BP62", "M40"]
X1_SUFFIX = ["", "", "", "+1", "+2", "-1", "-2", "-3", "-MS", "-MS+1", "-MS-1", "+3", "-5"]
X1_MISSING = ["nonexist.mat", "x.mat+3", "bl50", "vt10-MS", "ss-1.mat"]


# ---- B09 WP114o: -S (s1 protein, s2 nucleotide), two outputs naming one file (w1), a library subset behind the end of a sequence (b1) ----
S_FORMATS = [[], [], ["-m", "0"], ["-m", "1"], ["-m", "2"], ["-m", "3"], ["-m", "4"], ["-m", "5"], ["-m", "9"], ["-m", "9c"], ["-m", "9C"], ["-m", "8C"], ["-m", "10"], ["-m", "A"], ["-m", "BB"], ["-m", "6"], ["-m", "11"], ["-m", "B"],
             ["-m", "8"], ["-m", "9i"], ["-m", "7"]]
S_PROTEIN_OPTS = [[], [], ["-z", "0"], ["-z", "1"], ["-z", "2"], ["-z", "3"], ["-z", "4"], ["-z", "5"], ["-z", "6"], ["-z", "21"], ["-z", "-1"], ["-k", "100"], ["-E", "100"], ["-b", "3"], ["-d", "3"], ["-a"], ["-w", "80"], ["-L"],
                  ["-s", "BL62"], ["-s", "P250"], ["-s", "VT120"], ["-s", "MD40"], ["-f", "-12", "-g", "-3"], ["-Z", "1000"], ["-v", "10"], ["-N", "300"], ["-H"]]
S_DNA_OPTS = [[], [], ["-z", "1"], ["-z", "3"], ["-z", "6"], ["-z", "21"], ["-z", "-1"], ["-k", "100"], ["-E", "100"], ["-b", "3"], ["-d", "3"], ["-w", "80"], ["-a"]]
S_STRAND = [[], [], ["-3"], ["-i"], ["-U"], ["-r", "+3/-2"], ["-r", "+1/-1"], ["-n"], ["-f", "-10", "-g", "-2"]]
EXTRA_PROTEIN = list("BZXJOUjouxbz*")
EXTRA_DNA = list("NRYKMSWnryk")


def case_mix(r, seq, extra, nt):
    """lower-case runs, letters of the extended alphabet and (protein) hyphens"""
    mode = r.random()
    out = list(seq)
    if mode < .25:
        out = [c.lower() for c in out]
    elif mode < .75:
        for _ in range(r.choice([1, 2, 3, 5])):
            a = r.randint(0, len(out))
            b = min(len(out), a + r.randint(1, 60))
            for k in range(a, b):
                out[k] = out[k].lower()
    if r.random() < .3 and extra:
        for _ in range(r.choice([1, 2, 4, 8])):
            out.insert(r.randint(0, len(out)), r.choice(extra))
    if r.random() < .15 and not nt:
        for _ in range(r.choice([1, 2])):
            out.insert(r.randint(0, len(out)), "-")
    return "".join(out)


def related_library(r, q, alpha, nt, n, extra, mixed):
    lib = []
    qlen = len(q)
    for i in range(n):
        if r.random() < .6:
            a = r.randint(0, qlen // 3)
            b = r.randint(qlen // 2, qlen)
            frag = q[a:b]
            if nt and r.random() < .4:
                frag = revcomp(frag)
            seq = rand(r, r.randint(0, 80), alpha) + mutate(r, frag, r.choice([.02, .1, .25]), alpha) + rand(r, r.randint(0, 80), alpha)
        else:
            seq = rand(r, r.choice([30, 100, 250]), alpha)
        if mixed and r.random() < .7:
            seq = case_mix(r, seq, extra if r.random() < .5 else [], nt)
        lib.append(fasta("lib%d some desc %s" % (i, rand(r, r.randint(0, 20), "abcdef ghij")), seq))
    return "".join(lib)


def case_s(r, nt):
    alpha = "ACGT" if nt else AA
    q = rand(r, r.choice([40, 80, 150, 300]), alpha)
    extra = EXTRA_DNA + ([] if r.random() < .8 else ["x", "X"]) if nt else EXTRA_PROTEIN
    lib = related_library(r, q, alpha, nt, r.choice([1, 2, 3, 6, 12]), extra, True)
    qq = q
    if r.random() < .75:
        qq = case_mix(r, q, extra if r.random() < .5 else [], nt)
    if r.random() < .06:
        qq = qq.lower()
    argv = ["-S"] + r.choice(S_FORMATS) + r.choice(S_DNA_OPTS if nt else S_PROTEIN_OPTS) + (r.choice(S_STRAND) if nt else [])
    if r.random() < .3:
        argv += r.choice(S_STRAND if nt else S_PROTEIN_OPTS)
    return argv, fasta("q%d query seq" % r.randint(0, 99), qq), lib


W_FORMATS = ["0", "1", "2", "3", "4", "5", "6", "7", "8", "9", "9c", "9C", "10", "A", "BB", "B", "9i", "8C", "11", "0", "6", "9"]
W_EXTRA = [[], [], ["-b", "20"], ["-b", "30", "-d", "30"], ["-E", "1000"], ["-E", "1000", "-a"], ["-w", "80"], ["-z", "3"], ["-a"], ["-a", "-E", "10000"], ["-N", "400"]]


def case_w(r, nt):
    alpha = "ACGT" if nt else AA
    qlen = r.choice([60, 150, 300, 600])
    q = rand(r, qlen, alpha)
    lib = []
    for i in range(r.choice([2, 4, 8, 12, 20])):
        if r.random() < .75:
            a = r.randint(0, qlen // 3)
            b = r.randint(qlen // 2, qlen)
            seq = rand(r, r.randint(0, 40), alpha) + mutate(r, q[a:b], r.choice([.02, .1, .2]), alpha) + rand(r, r.randint(0, 40), alpha)
        else:
            seq = rand(r, r.choice([30, 100, 250]), alpha)
        lib.append(fasta("lib%d some desc %s" % (i, rand(r, r.randint(0, 30), "abcdef ghij")), seq))
    names = ["f.txt", "g.txt"]
    pool = ["f.txt"] if r.random() < .5 else names
    count = r.choice([2, 2, 3, 4])
    entries = [r.choice(W_FORMATS) + " " + r.choice(pool if r.random() < .85 else names) for _ in range(count)]
    if len({e.split()[1] for e in entries}) == len(entries) and count > 1 and r.random() < .7:
        entries[1] = entries[1].split()[0] + " " + entries[0].split()[1]
    argv = []
    for e in entries:
        argv += ["-m", "F" + e]
    if r.random() < .5:
        argv += ["-O", r.choice(names)]
    if r.random() < .4:
        argv += ["-m", r.choice(W_FORMATS)]
    argv += r.choice(W_EXTRA)
    if nt:
        argv += r.choice([[], ["-3"], ["-i"], ["-U"]])
    return argv, fasta("q%d query seq" % r.randint(0, 99), q), "".join(lib)


def case_b(r, nt):
    alpha = "ACGT" if nt else AA
    qlen = r.choice([40, 80, 150, 300])
    q = rand(r, qlen, alpha)
    start = r.choice([2, 5, 11, 20, 30, 41, 60])
    stop = r.choice([None, None, None, start + 30, start + 80, start + 200])
    lib = []
    for i in range(r.choice([2, 3, 4, 6, 10, 20])):
        x = r.random()
        if x < .35:
            seq = rand(r, r.randint(0, start + 3), alpha)   # shorter than the start: a negative length
        elif x < .6:
            a = r.randint(0, qlen // 3)
            b = r.randint(qlen // 2, qlen)
            seq = rand(r, r.randint(0, 40), alpha) + mutate(r, q[a:b], r.choice([.02, .1]), alpha) + rand(r, r.randint(0, 40), alpha)
        else:
            seq = rand(r, r.choice([30, 80, 150]), alpha)
        lib.append(fasta("lib%d desc" % i, seq))
    if r.random() < .85:   # the first record of a chain with a negative length writes before the buffer: kept rare
        lib[0] = fasta("lib0 desc", rand(r, start + r.randint(30, 150), alpha))
    argv = r.choice(S_FORMATS) + r.choice(S_DNA_OPTS if nt else S_PROTEIN_OPTS) + (r.choice(S_STRAND) if nt else [])
    if r.random() < .2:
        argv = ["-S"] + argv
    spec = "l.fa:%d-%s" % (start, "" if stop is None else stop)
    return argv, fasta("q query", q), "".join(lib), spec


def cases_wp114o(set_name, r, n_rows):
    for i in range(n_rows):
        nt = {"s1": False, "s2": True}.get(set_name, r.random() < (.3 if set_name == "w1" else .35))
        row = {"set": set_name, "id": i, "files": {}, "kind": "dna" if nt else "protein"}
        if set_name in ("s1", "s2"):
            argv, row["query"], row["library"] = case_s(r, nt)
        elif set_name == "w1":
            argv, row["query"], row["library"] = case_w(r, nt)
        else:
            argv, row["query"], row["library"], row["l_arg"] = case_b(r, nt)
        row["argv"] = argv
        row["usec_requested"] = r.randint(0, 999999)
        yield row


def build_shim(base):
    """the CPU-time shim: its source is times_zero.c next to this script; the object is made in the work directory"""
    src = os.path.join(os.path.dirname(os.path.abspath(__file__)), "times_zero.c")
    lib = os.path.join(base, "times_zero.so")
    subprocess.run(["cc", "-shared", "-fPIC", "-O1", "-o", lib, src], check=True)
    SHIM["lib"] = lib


def preload():
    return FAKETIME_LIB if SHIM["lib"] is None else SHIM["lib"] + ":" + FAKETIME_LIB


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
    if set_name in SHIM_SETS:
        yield from cases_wp114o(set_name, r, n_rows)
        return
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
        elif set_name == "o1":
            argv += pick(r, HTML_LAV_BLAST) + (pick(r, DISPLAY) if r.random() < 0.3 else []) + (pick(r, NT_STRAND) if nt and r.random() < 0.5 else [])
        elif set_name == "o2":
            argv += pick(r, OUTPUT_FILE_OPTS) + (pick(r, DISPLAY) if r.random() < 0.3 else []) + (pick(r, NT_STRAND) if nt and r.random() < 0.4 else [])
        elif set_name == "z6":
            argv += ["-z", "6"] + pick(r, Z6_OPTS) + (pick(r, Z6_OPTS) if r.random() < 0.5 else [])
            if nt and any(a == "-s" for a in argv):
                argv = [a for a in argv]
                k = argv.index("-s")
                del argv[k:k + 2]
            if nt and r.random() < 0.4:
                argv += pick(r, NT_STRAND)
        elif set_name == "f1":
            records, lengths_f1 = record_list(lib), [len(sq) for _, sq in record_list(lib)]
            t = r.choice([0, 1, 2, 3, 5, 6, 0] if nt else [0, 2, 5, 6, 0])
            text = lib if t == 0 else LIB_WRITERS[t](r, records, nt)
            sep = r.choice([" ", "^"])
            row["library"] = text
            row["l_arg"] = "l.fa" + (sep + str(t) if t else (r.choice(["", "", " 0", "^0"])))
            if r.random() < 0.5:
                lo_cap = max(1, min(lengths_f1) - 2)
                a = r.randint(1, lo_cap)
                b = r.randint(a + 5, a + 250)
                form = r.choice(SUBSET_FORMS)
                subset = form % (a,) if form in ("%d", "%d-", "-%d") and form.count("%d") == 1 else form % (a, b)
                if form == "-%d":
                    subset = "-%d" % b
                row["l_arg"] = "l.fa:" + subset + row["l_arg"][len("l.fa"):]
            if r.random() < 0.25:
                qres = "".join(qtext.splitlines()[1:])
                a = r.randint(1, max(1, len(qres) // 3))
                row["q_arg"] = "q.fa:%d-%d" % (a, r.randint(a + 20, len(qres)))
            argv += r.choice([[], [], ["-m", "9c"], ["-m", "10"], ["-m", "8C"], ["-m", "6"], ["-m", "BB"], ["-m", "0"], ["-w", "80"], ["-b", "3"], ["-m", "9"], ["-d", "3"]])
        elif set_name == "x1":
            mode = r.random()
            if mode < 0.55:
                row["files"]["m.mat"] = protein_matrix_file(r)
                argv += ["-s", "m.mat"]
            elif mode < 0.9:
                argv += ["-s", r.choice(X1_NAMES) + r.choice(X1_SUFFIX)]
            elif mode < 0.95:
                argv += ["-s", r.choice(X1_MISSING)]
            else:
                argv += ["-r", r.choice(["+3/-2", "+5/-4", "+1/-1"])]
            argv += r.choice([[], [], ["-f", "-12", "-g", "-3"], ["-f", "-8"], ["-g", "-1"], ["-z", "0"], ["-z", "2"], ["-z", "3"], ["-z", "4"], ["-z", "21"], ["-k", "100"], ["-z", "-1"], ["-S"], ["-H"]])
            argv += r.choice([[], [], ["-m", "9c"], ["-m", "0"], ["-m", "10"], ["-m", "BB"], ["-m", "8C"], ["-b", "3"], ["-E", "100"], ["-m", "9"], ["-m", "A"]])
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
        row["library"] = row.get("library", lib)
        row["usec_requested"] = r.randint(0, 999999)
        yield row


def run_program(argv, files, env, base, timeout=30):
    """One run in a fresh directory; returns the process and the files the program wrote (name -> text)."""
    with tempfile.TemporaryDirectory(dir=base) as cwd:
        for name, text in files.items():
            with open(os.path.join(cwd, name), "w", newline="") as f:
                f.write(text)
        p = subprocess.run(["/usr/bin/ssearch36", "-T", "1"] + argv, cwd=cwd, env=env, capture_output=True, timeout=timeout)
        written = {}
        for root, _, names in os.walk(cwd):
            for name in names:
                rel = os.path.relpath(os.path.join(root, name), cwd)
                if rel not in files:
                    with open(os.path.join(root, name), "rb") as f:
                        written[rel] = mask(f.read().decode("latin-1"))
        return p, written


def mask(s):
    return re.sub(r"(Scan time:|Display time:)\s+[0-9.]+", r"\1 X", s)


def measure(row, lib_name, workdir):
    files = {"q.fa": row["query"], "l.fa": row["library"], **row["files"]}
    argv = row["argv"] + [row.get("q_arg", "q.fa"), row.get("l_arg", "l.fa")]
    env = {"PATH": "/usr/bin:/bin", "LC_ALL": "C", "LD_PRELOAD": preload(), "FAKETIME": "2026-01-01 00:00:00.%06d" % row["usec_requested"]}
    seen = int(subprocess.run([sys.executable, "-I", "-c", PROBE], env=env, capture_output=True, text=True, timeout=60).stdout)
    runs = []
    for _ in range(2):
        try:
            p, written = run_program(argv, files, env, workdir)
            runs.append((p.returncode, mask(p.stdout.decode("latin-1")), p.stderr.decode("latin-1"), written))
        except subprocess.TimeoutExpired:
            runs.append((-999, "", "timeout", {}))
            runs.append(runs[0])   # a run that does not end within the limit is not repeated
            break
    out = {k: row[k] for k in ("set", "id", "kind", "argv")}
    for k in ("q_arg", "l_arg"):
        if k in row:
            out[k] = row[k]
    if row["files"]:
        out["files"] = row["files"]
    out.update(query=row["query"], lib_name=lib_name, usec=seen)
    rc, so, se, written = runs[0]
    stable = runs[0] == runs[1]
    if rc in (0, 1) and stable:   # rc 1 is the deterministic exit of validate_params (a hyphen in a protein query, -S with a matrix file without X)
        out.update(status="ok", rc=rc, stdout=so, stderr=se)
        if written:
            out["out_files"] = written
    else:
        out.update(status="refused", rc=rc, stdout="", stderr=se[-300:], nondeterministic=not stable)
    out["valgrind"] = "not run"
    if any(x[0] == -999 for x in runs):
        out["valgrind"] = "skipped: the run does not end (no end within %d s)" % 30
    return out, argv, files, env


def valgrind(argv, files, env, workdir, expected_rc=0):
    try:
        with tempfile.TemporaryDirectory(dir=workdir) as cwd:
            for name, text in files.items():
                with open(os.path.join(cwd, name), "w", newline="") as f:
                    f.write(text)
            p = subprocess.run(["valgrind", "--error-exitcode=99", "-q", "/usr/bin/ssearch36", "-T", "1"] + argv, cwd=cwd, env=env, capture_output=True, timeout=900)
        err = p.stderr.decode("latin-1").strip().splitlines()
        first = next((x for x in err if "==" in x), err[0] if err else "")
        return "clean" if p.returncode == expected_rc else "exit %d: %s" % (p.returncode, first[:200])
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
        if set_name in SHIM_SETS:
            build_shim(workdir)
        for k, row in enumerate(cases(set_name, r, rows_per_set)):
            key = next((k2 for k2, v in libs.items() if v == row["library"]), None)
            if key is None:
                key = "l%04d" % len(libs)
                libs[key] = row["library"]
            res, argv, files, env = measure(row, key, workdir)
            if (k % VALGRIND_EVERY == 0 or res["status"] == "refused" or set_name in VALGRIND_ALL) and not res["valgrind"].startswith("skipped"):
                res["valgrind"] = valgrind(argv, files, env, workdir, res["rc"] if res["status"] == "ok" else 0)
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
