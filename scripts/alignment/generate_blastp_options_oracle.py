#!/usr/bin/env python3
"""B09 WP114c (F496 - F4xx, audit rows R15-14b + R15-14c) oracle of `blastp` of the installed BLAST+ 2.12.0 over the matrices and the options the first oracle (generate_blastp_cbs_oracle.py: BLOSUM62, default options) did not vary.
Every CASE is one generated protein query against a small generated protein database (makeblastdb -dbtype prot, then blastp -db ... -outfmt 5 -num_threads 1, so that the bit score and E-value are the printed
strings) with one option set; the whole case (makeblastdb + blastp) is run TWICE and the two outputs are compared byte for byte (a difference is recorded as `nondeterministic` and would fail the corpus test); a database that makeblastdb itself refuses is recorded as `dbrefused` (the refusal is repeated and compared too) and is not a blastp case.
Pieces (`--piece`):
  matrices  - the seven matrices beyond BLOSUM62 (BLOSUM45 BLOSUM50 BLOSUM80 BLOSUM90 PAM30 PAM70 PAM250) x -comp_based_stats 0 / 1 / 2 / 3 x the gap costs the NCBI table has for the matrix x -evalue,
              related / composition-skewed / low-complexity / two-domain / unrelated pairs, databases of 1 - 4 subjects (the default word / threshold / window of the matrix are those of the program);
  options   - groups of 300+ cases each varying ONE option family on BLOSUM62 (and a mixed group varying several): seg, soft_masking, lcase_masking, word_size, threshold, window_size, dbsize, searchsp, xdrop_ungap,
              xdrop_gap, xdrop_gap_final, ungapped, x_residues, evalue, max_target_seqs, max_hsps, combos.
Output (OUT = a gzip TSV, rows = HSPs) and `OUT` with `_cases` before the extension (one row per case: group, options, query, subjects, program status / message, effective search space, ...).
The generator writes only into its own work directory; it REFUSES (SystemExit) an output path that is absolute, starts with `~` or has a `..` component.
Usage: python3 scripts/alignment/generate_blastp_options_oracle.py --piece matrices|options OUT.tsv.gz [cases-per-group] [seed]      (needs BLAST+ 2.12.0; OUT is a relative path without `..`)"""
import gzip
import os
import random
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor

AA = "ACDEFGHIKLMNPQRSTVWY"
MATRIX_GAPS = {  # gap costs of the NCBI tables (blast_stat.c) per matrix: (open, extend)
    "BLOSUM45": [(13, 3), (12, 3), (11, 3), (10, 3), (16, 2), (15, 2), (14, 2), (13, 2), (12, 2), (19, 1), (18, 1), (17, 1), (16, 1)],
    "BLOSUM50": [(13, 3), (12, 3), (11, 3), (10, 3), (9, 3), (16, 2), (15, 2), (14, 2), (13, 2), (12, 2), (19, 1), (18, 1), (17, 1), (16, 1), (15, 1)],
    "BLOSUM80": [(25, 2), (13, 2), (9, 2), (8, 2), (7, 2), (6, 2), (11, 1), (10, 1), (9, 1)],
    "BLOSUM90": [(9, 2), (8, 2), (7, 2), (6, 2), (11, 1), (10, 1), (9, 1)],
    "PAM30": [(7, 2), (6, 2), (5, 2), (10, 1), (9, 1), (8, 1), (15, 3), (14, 2), (14, 1), (13, 3)],
    "PAM70": [(8, 2), (7, 2), (6, 2), (11, 1), (10, 1), (9, 1), (12, 3), (11, 2)],
    "PAM250": [(15, 3), (14, 3), (13, 3), (12, 3), (11, 3), (17, 2), (16, 2), (15, 2), (14, 2), (13, 2), (21, 1), (20, 1), (19, 1), (18, 1), (17, 1)],
}
BLOSUM62_GAPS = [(11, 1), (11, 1), (11, 1), (10, 1), (9, 1), (12, 1), (13, 1), (11, 2), (10, 2), (9, 2), (8, 2), (7, 2), (6, 2)]
GROUPS = ["seg", "soft_masking", "lcase_masking", "word_size", "threshold", "window_size", "dbsize", "searchsp", "xdrop_ungap", "xdrop_gap", "xdrop_gap_final", "ungapped", "x_residues", "evalue",
          "max_target_seqs", "max_hsps", "combos"]
OPTION_KEYS = ["matrix", "gapopen", "gapextend", "comp_based_stats", "evalue", "word_size", "threshold", "window_size", "xdrop_ungap", "xdrop_gap", "xdrop_gap_final", "ungapped", "dbsize", "searchsp",
               "seg", "soft_masking", "lcase_masking", "max_target_seqs", "max_hsps"]


def rand(r, alpha, n, weights=None):
    return "".join(r.choices(alpha, weights=weights, k=n))


def mutate(r, s, p, alpha=AA, weights=None):
    out = []
    for c in s:
        x = r.random()
        if x < p * 0.8:
            out.append(r.choices(alpha, weights=weights)[0])
        elif x < p * 0.9:
            continue
        elif x < p:
            out.append(c + rand(r, alpha, r.randint(1, 3), weights))
        else:
            out.append(c)
    return "".join(out)


def skew(r):
    k = r.randint(3, 8)
    chosen = r.sample(AA, k)
    return [r.choice([6, 10, 20]) if a in chosen else 1 for a in AA]


def lowcomplexity(r, n):
    """a block of a few residues repeated (SEG fodder)"""
    unit = rand(r, AA, r.randint(1, 3))
    return "".join(unit[i % len(unit)] if r.random() < 0.85 else r.choice(AA) for i in range(n))


def make_pair(r, kind):
    wq = ws = None
    if kind in ("biasq", "biasboth", "lowc"):
        wq = skew(r)
    if kind in ("biass", "biasboth"):
        ws = wq if (kind == "biasboth" and r.random() < 0.5) else skew(r)
    if kind == "lowc":
        ws = wq
    core_w = wq if wq is not None else ws
    core = rand(r, AA, r.randint(35, 110), core_w)
    mut = r.choice([0.05, 0.15, 0.25, 0.4])
    q = rand(r, AA, r.randint(15, 120), wq) + core + rand(r, AA, r.randint(15, 120), wq)
    if kind == "twodomain":
        core2 = rand(r, AA, r.randint(30, 80))
        q = rand(r, AA, r.randint(10, 60)) + core + rand(r, AA, r.randint(20, 70)) + core2 + rand(r, AA, r.randint(10, 60))
        s = rand(r, AA, r.randint(10, 80)) + mutate(r, core, mut) + rand(r, AA, r.randint(20, 90)) + mutate(r, core2, mut) + rand(r, AA, r.randint(10, 80))
    elif kind == "lowc":
        s = rand(r, AA, r.randint(10, 80), ws) + mutate(r, core, mut, AA, ws) + rand(r, AA, r.randint(10, 150), ws)
    elif kind == "lowcseg":  # low-complexity blocks embedded in both sequences: SEG masks them
        lc = lowcomplexity(r, r.randint(20, 50))
        q = rand(r, AA, r.randint(20, 90)) + lc + rand(r, AA, r.randint(10, 40)) + core + rand(r, AA, r.randint(15, 80))
        s = rand(r, AA, r.randint(10, 80)) + mutate(r, lc, 0.1) + rand(r, AA, r.randint(10, 40)) + mutate(r, core, mut) + rand(r, AA, r.randint(10, 100))
    elif kind == "unrelated":
        q = rand(r, AA, r.randint(30, 200))
        s = rand(r, AA, r.randint(30, 250))
    elif kind == "repeat":  # a repeated motif: several HSPs on different diagonals
        unit = rand(r, AA, r.randint(18, 40))
        q = rand(r, AA, r.randint(10, 40)) + unit + rand(r, AA, r.randint(5, 25)) + mutate(r, unit, 0.1) + rand(r, AA, r.randint(10, 40))
        s = rand(r, AA, r.randint(10, 50)) + mutate(r, unit, 0.15) + rand(r, AA, r.randint(5, 40)) + mutate(r, unit, 0.2) + rand(r, AA, r.randint(10, 50))
    else:
        s = rand(r, AA, r.randint(10, 150), ws) + mutate(r, core, mut) + rand(r, AA, r.randint(10, 150), ws)
    subjects = [s]
    return q, subjects


def extra_subjects(r, n):
    out = []
    for _ in range(n):
        out.append(rand(r, AA, r.randint(40, 250), r.choice([None, skew(r)])))
    return out


def insert_x(r, s, ambiguous="X", count=None):
    """replaces / inserts ambiguity letters: single residues, runs, ends"""
    s = list(s)
    n = count if count is not None else r.randint(1, 8)
    for _ in range(n):
        letter = r.choice(ambiguous)
        kind = r.random()
        pos = r.randrange(len(s))
        if kind < 0.5:
            s[pos] = letter
        elif kind < 0.8:
            run = r.randint(2, 7)
            for k in range(pos, min(len(s), pos + run)):
                s[k] = letter
        else:
            s.insert(pos, letter)
    return "".join(s)


def lowercase_regions(r, s):
    s = list(s)
    for _ in range(r.randint(1, 4)):
        a = r.randrange(len(s))
        b = min(len(s), a + r.randint(5, 40))
        for k in range(a, b):
            s[k] = s[k].lower()
    return "".join(s)


def run_blastp(d, q, subjects, opts):
    with open(os.path.join(d, "q.fa"), "w") as f:
        f.write(">q\n" + q + "\n")
    with open(os.path.join(d, "db.fa"), "w") as f:
        for i, s in enumerate(subjects):
            f.write(">s%d\n%s\n" % (i + 1, s))
    mk = subprocess.run(["makeblastdb", "-in", os.path.join(d, "db.fa"), "-dbtype", "prot", "-out", os.path.join(d, "db")], capture_output=True, text=True)
    if mk.returncode != 0:
        return None, "makeblastdb: " + mk.stderr.strip().replace("\n", " ").replace(d, "<dir>")
    cmd = ["blastp", "-query", os.path.join(d, "q.fa"), "-db", os.path.join(d, "db"), "-outfmt", "5", "-num_threads", "1"]
    for k in OPTION_KEYS:
        v = opts.get(k)
        if v is None:
            continue
        flag = "-" + k
        if k in ("ungapped", "lcase_masking"):
            if v:
                cmd.append(flag)
            continue
        cmd += [flag, str(v)]
    out = subprocess.run(cmd, capture_output=True, text=True)
    return out, " ".join(cmd[1:])


def parse(out):
    if out.returncode != 0:
        return "refused", out.stderr.strip().replace("\n", " ").replace("\t", " "), [], {}
    root = ET.fromstring(out.stdout)
    rows = []
    for hit in root.iter("Hit"):
        sid = hit.findtext("Hit_def").split()[0] if hit.findtext("Hit_def") else hit.findtext("Hit_id")
        for h in hit.iter("Hsp"):
            rows.append([sid, h.findtext("Hsp_query-from"), h.findtext("Hsp_query-to"), h.findtext("Hsp_hit-from"), h.findtext("Hsp_hit-to"), h.findtext("Hsp_score"),
                         h.findtext("Hsp_bit-score"), h.findtext("Hsp_evalue"), h.findtext("Hsp_identity"), h.findtext("Hsp_positive"), h.findtext("Hsp_align-len")])
    st = {}
    stats = root.find(".//Statistics")
    if stats is not None:
        for tag in ("db-num", "db-len", "hsp-len", "eff-space", "kappa", "lambda", "entropy"):
            st[tag] = stats.findtext("Statistics_" + tag) or ""
    return "ok", "", rows, st


def case_options(r, group, piece):
    """returns (kind, options dict, number of extra subjects, query/subject transformer name)"""
    o = {"matrix": None, "gapopen": None, "gapextend": None, "comp_based_stats": r.choice([0, 1, 2, 3]), "evalue": None}
    kinds = ["related", "related", "biasq", "biass", "biasboth", "lowc", "twodomain", "unrelated", "repeat"]
    kind = r.choice(kinds)
    extra = 0 if r.random() < 0.75 else r.randint(1, 3)
    tweak = None
    if piece == "matrices":
        m = group
        o["matrix"] = m
        o["gapopen"], o["gapextend"] = r.choice(MATRIX_GAPS[m])
        o["evalue"] = r.choice([None, None, None, 10, 1, 1e-3, 100])
        if r.random() < 0.25:
            kind = r.choice(["lowc", "lowcseg"])
        return kind, o, extra, tweak
    # options pieces: BLOSUM62 with an NCBI gap pair
    if r.random() < 0.6:
        o["gapopen"], o["gapextend"] = r.choice(BLOSUM62_GAPS)
    if group == "seg":
        kind = r.choice(["lowcseg", "lowcseg", "lowc", "biasq", "biasboth", "related", "repeat"])
        o["seg"] = r.choice(["yes", "yes", "yes", "12 2.2 2.5", "10 1.8 2.1", "8 1.5 2.0", "15 2.0 2.4", "20 2.3 2.6", "no", "12 1.9 2.3"])
        o["soft_masking"] = r.choice([None, "true", "false", "false"])
    elif group == "soft_masking":
        kind = r.choice(["lowcseg", "lowc", "biasq", "related", "repeat"])
        o["seg"] = r.choice(["yes", "yes", "10 1.8 2.1", "12 2.2 2.5"])
        o["soft_masking"] = r.choice(["true", "false"])
        if r.random() < 0.4:
            tweak = "lower"
            o["lcase_masking"] = True
    elif group == "lcase_masking":
        kind = r.choice(["related", "related", "twodomain", "lowc", "repeat", "biasq"])
        o["lcase_masking"] = True
        o["soft_masking"] = r.choice([None, "true", "false"])
        tweak = "lower"
    elif group == "word_size":
        o["word_size"] = r.choice([2, 2, 3, 3, 4, 4, 5, 5, 6, 7])
        if r.random() < 0.3:
            o["threshold"] = r.choice([8, 10, 11, 12, 13, 14, 16, 18, 20, 22])
    elif group == "threshold":
        o["threshold"] = r.choice([1, 5, 8, 9, 10, 11, 12, 13, 14, 15, 16, 18, 20, 22, 25, 30, 50, 100, 1000])
    elif group == "window_size":
        o["window_size"] = r.choice([0, 0, 1, 3, 5, 10, 15, 20, 25, 30, 40, 40, 60, 80, 100, 200])
    elif group == "dbsize":
        o["dbsize"] = r.choice([1, 10, 100, 1000, 12345, 100000, 1000000, 50000000, 1000000000, 20000000000])
        o["evalue"] = r.choice([None, 10, 1, 1e-3, 1e-10, 1000])
    elif group == "searchsp":
        o["searchsp"] = r.choice([1, 100, 5000, 100000, 12345678, 1000000000, 100000000000])
        o["evalue"] = r.choice([None, 10, 1, 1e-3, 1e-10, 1000])
    elif group == "xdrop_ungap":
        o["xdrop_ungap"] = r.choice([1, 2, 3, 4, 5, 6, 7, 8, 10, 12, 15, 20, 30, 50])
    elif group == "xdrop_gap":
        o["xdrop_gap"] = r.choice([1, 2, 3, 5, 8, 10, 12, 15, 20, 25, 30, 40, 60])
    elif group == "xdrop_gap_final":
        o["xdrop_gap_final"] = r.choice([1, 5, 10, 15, 20, 25, 30, 40, 50, 80, 100])
        if r.random() < 0.3:
            o["xdrop_gap"] = r.choice([5, 10, 15, 20])
    elif group == "ungapped":
        o["ungapped"] = True
        o["comp_based_stats"] = 0 if r.random() < 0.9 else r.choice([1, 2, 3])  # the program refuses a composition-based search without gaps
        o["evalue"] = r.choice([None, 10, 1, 1e-3, 100])
        o["gapopen"] = o["gapextend"] = None
        kind = r.choice(["related", "twodomain", "repeat", "repeat", "unrelated", "biasq", "lowc"])
    elif group == "x_residues":
        tweak = r.choice(["xq", "xs", "xboth", "ambig", "rare", "rare"])
    elif group == "evalue":
        o["evalue"] = r.choice([1e-100, 1e-50, 1e-30, 1e-20, 1e-10, 1e-5, 1e-4, 1e-3, 0.01, 0.1, 1, 5, 10, 50, 100, 1000, 20000])
    elif group == "max_target_seqs":
        o["max_target_seqs"] = r.choice([1, 1, 2, 3, 4, 5, 8])
        extra = r.randint(3, 10)
    elif group == "max_hsps":
        o["max_hsps"] = r.choice([1, 1, 2, 3, 4, 6])
        kind = r.choice(["repeat", "twodomain", "twodomain", "related"])
    elif group == "combos":
        o["matrix"] = r.choice([None, None, "BLOSUM45", "BLOSUM50", "BLOSUM80", "BLOSUM90", "PAM30", "PAM70", "PAM250"])
        if o["matrix"]:
            o["gapopen"], o["gapextend"] = r.choice(MATRIX_GAPS[o["matrix"]])
        if r.random() < 0.5:
            o["word_size"] = r.choice([2, 3, 4, 5])
        if r.random() < 0.5:
            o["threshold"] = r.choice([9, 11, 13, 16, 20])
        if r.random() < 0.4:
            o["window_size"] = r.choice([0, 10, 20, 40, 60])
        if r.random() < 0.3:
            o["xdrop_ungap"] = r.choice([4, 7, 10])
        if r.random() < 0.3:
            o["xdrop_gap"] = r.choice([8, 15, 25])
        if r.random() < 0.3:
            o["xdrop_gap_final"] = r.choice([15, 25, 40])
        if r.random() < 0.4:
            o["evalue"] = r.choice([1e-10, 1e-3, 1, 100])
        if r.random() < 0.3:
            o["dbsize"] = r.choice([1000, 100000, 100000000])
        if r.random() < 0.4:
            o["seg"] = r.choice(["yes", "10 1.8 2.1"])
            o["soft_masking"] = r.choice(["true", "false"])
            kind = r.choice(["lowcseg", "lowc"])
        if r.random() < 0.2:
            tweak = "xboth"
        if r.random() < 0.25:
            o["max_target_seqs"] = r.choice([1, 2, 3])
            extra = r.randint(3, 8)
        if r.random() < 0.25:
            o["max_hsps"] = r.choice([1, 2])
        if r.random() < 0.2:
            o["ungapped"] = True
            o["comp_based_stats"] = 0
            o["gapopen"] = o["gapextend"] = None
    return kind, o, extra, tweak


def build_case(r, group, piece):
    kind, o, extra, tweak = case_options(r, group, piece)
    q, subjects = make_pair(r, kind)
    subjects = subjects + extra_subjects(r, extra)
    if tweak == "lower":
        q = lowercase_regions(r, q)
    elif tweak == "xq":
        q = insert_x(r, q)
    elif tweak == "xs":
        subjects = [insert_x(r, s) if i == 0 or r.random() < 0.3 else s for i, s in enumerate(subjects)]
    elif tweak == "xboth":
        q = insert_x(r, q)
        subjects = [insert_x(r, s) for s in subjects]
    elif tweak == "ambig":
        q = insert_x(r, q, "XBZ")
        subjects = [insert_x(r, s, "XBZ") for s in subjects]
    elif tweak == "rare":
        # the rarely used letters: selenocysteine U, pyrrolysine O, leucine/isoleucine J and the stop symbol *
        rare = r.choice(["U", "O", "J", "*", "UO", "UJ", "OJ*", "UOJ*"])
        which = r.choice(["q", "s", "both"])
        if which in ("q", "both"):
            q = insert_x(r, q, rare)
        if which in ("s", "both"):
            subjects = [insert_x(r, s, rare) for s in subjects]
    return kind, o, q, subjects


def format_options(o):
    return ";".join("%s=%s" % (k, ("1" if o[k] is True else o[k])) for k in OPTION_KEYS if o.get(k) is not None)


def run_case(idx, group, piece, kind, o, q, subjects):
    with tempfile.TemporaryDirectory() as d1:
        out1, cmd = run_blastp(d1, q, subjects, o)
        if out1 is None:
            # makeblastdb refuses the generated database (the program never ran): the refusal must repeat with the same message
            out2, cmd2 = run_blastp(d1, q, subjects, o)
            return idx, group, kind, o, q, subjects, "dbrefused", cmd, [], {}, out2 is None and cmd2 == cmd
        out2, _ = run_blastp(d1, q, subjects, o)  # the same files and paths: the XML header carries them
        same = (out1.returncode == out2.returncode and out1.stdout == out2.stdout and out1.stderr == out2.stderr)
        status, msg, rows, st = parse(out1)
        return idx, group, kind, o, q, subjects, status, msg, rows, st, same


def main():
    args = sys.argv[1:]
    if len(args) < 3 or args[0] != "--piece" or args[1] not in ("matrices", "options"):
        raise SystemExit(__doc__)
    piece, out = args[1], args[2]
    if os.path.isabs(out) or ".." in out.replace("\\", "/").split("/") or out.startswith("~"):
        raise SystemExit("refused: the output path must be relative to the work directory (no absolute path, no .., no ~)")
    per_group = int(args[3]) if len(args) > 3 else 320
    seed = int(args[4]) if len(args) > 4 else 20261221
    r = random.Random(seed + (0 if piece == "options" else 7))
    groups = list(MATRIX_GAPS) if piece == "matrices" else GROUPS
    cases = []
    for g in groups:
        for _ in range(per_group):
            cases.append((g,) + build_case(r, g, piece))
    results = []
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(run_case, i, g, piece, kind, o, q, subjects) for i, (g, kind, o, q, subjects) in enumerate(cases)]
        for f in futs:
            results.append(f.result())
    hsp_lines = ["case\tsubject\tqstart\tqend\tsstart\tsend\tscore\tbits\tevalue\tidentities\tpositives\tlength"]
    case_lines = ["case\tgroup\tkind\toptions\tstatus\tmessage\tdeterministic\tdb_num\tdb_len\thsp_len\teff_space\tkappa\tlambda\tentropy\tquery\tsubjects"]
    nondet = refused = dbrefused = 0
    for idx, group, kind, o, q, subjects, status, msg, rows, st, same in results:
        if not same:
            nondet += 1
        if status == "refused":
            refused += 1
        if status == "dbrefused":
            dbrefused += 1
        case_lines.append("\t".join([str(idx), group, kind, format_options(o), status, msg if status != "ok" else "", "1" if same else "0"]
                                    + [st.get(t, "") for t in ("db-num", "db-len", "hsp-len", "eff-space", "kappa", "lambda", "entropy")]
                                    + [q, ",".join("s%d:%s" % (k + 1, s) for k, s in enumerate(subjects))]))
        for row in rows:
            hsp_lines.append("\t".join([str(idx)] + row))
    d_ = os.path.dirname(out)
    stem, _, rest = os.path.basename(out).partition(".")
    cases_path = os.path.join(d_, stem + "_cases." + rest) if rest else os.path.join(d_, stem + "_cases")
    for path, lines in ((out, hsp_lines), (cases_path, case_lines)):
        with open(path, "wb") as raw:
            with gzip.GzipFile(filename="", mode="wb", fileobj=raw, compresslevel=9, mtime=0) as gz:
                gz.write(("\n".join(lines) + "\n").encode())
    print("piece", piece, "cases", len(cases), "hsp rows", len(hsp_lines) - 1, "nondeterministic", nondet, "refused by the program", refused, "database refused by makeblastdb", dbrefused, "->", out, cases_path)


if __name__ == "__main__":
    main()
