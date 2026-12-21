#!/usr/bin/env python3
"""B09 WP114h (F499 ff., audit row R15-14g) oracle of the `blastp` options that no earlier oracle varied, of the installed BLAST+ 2.12.0:
  task_short / task_fast (`-task blastp-short` / `blastp-fast`), qcov_hsp_perc, culling_limit, best_hit (`-best_hit_overhang` / `-best_hit_score_edge`), subject_besthit, use_sw_tback (`-use_sw_tback`),
  query_loc (`-query_loc`), subject_fasta (`-subject FASTA`, every subject its own database), multi_query (several query sequences per run), parse_deflines (`-parse_deflines`), many_subjects (databases of more
  than the preliminary hit-list size with a small `-max_target_seqs`) and combos (several of them together).
Every CASE is one run: one or several generated protein queries (a FASTA file) against generated subjects - either a database (makeblastdb -dbtype prot, then `blastp -db`) or `-subject FASTA` - with one option set,
`-outfmt 5 -num_threads 1` (so that the bit score and E-value are the printed strings). The whole case (makeblastdb + blastp) is run TWICE in the same files and the two outputs are compared byte for byte (a
difference is recorded as `nondeterministic` and would fail the corpus test); a database that makeblastdb itself refuses is recorded as `dbrefused` (the refusal is repeated and compared too).
Output (OUT = a gzip TSV, rows = HSPs) and `OUT` with `_cases` before the extension (one row per case: group, options, mode, program status / message, statistics of the first iteration, the queries and the
subjects as JSON `[[defline, sequence], ...]`, the iterations as JSON `[[Iteration_query-ID, Iteration_query-def, Iteration_query-len], ...]`).
HSP row: case, query index (0-based), Hit_id, Hit_def, Hit_accession, query from / to, hit from / to, score, bit score, E-value, identities, positives, alignment length.
The generator writes only into its own work directory; it REFUSES (SystemExit) an output path that is absolute, starts with `~` or has a `..` component.
Usage: python3 scripts/alignment/generate_blastp_more_oracle.py OUT.tsv.gz [cases-per-group] [seed] [group,group,...]      (needs BLAST+ 2.12.0; OUT is a relative path without `..`)"""
import gzip
import importlib.util
import json
import os
import random
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("base", os.path.join(HERE, "generate_blastp_options_oracle.py"))
base = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(base)
AA, rand, mutate, skew, make_pair, extra_subjects, insert_x, lowercase_regions = base.AA, base.rand, base.mutate, base.skew, base.make_pair, base.extra_subjects, base.insert_x, base.lowercase_regions
MATRIX_GAPS, BLOSUM62_GAPS = base.MATRIX_GAPS, base.BLOSUM62_GAPS

GROUPS = ["task_short", "task_fast", "qcov_hsp_perc", "culling_limit", "best_hit", "subject_besthit", "use_sw_tback", "query_loc", "subject_fasta", "multi_query", "parse_deflines", "many_subjects", "combos", "refusals"]
OPTION_KEYS = ["task", "matrix", "gapopen", "gapextend", "comp_based_stats", "evalue", "word_size", "threshold", "window_size", "xdrop_ungap", "xdrop_gap", "xdrop_gap_final", "ungapped", "dbsize", "searchsp",
               "seg", "soft_masking", "lcase_masking", "max_target_seqs", "max_hsps", "qcov_hsp_perc", "culling_limit", "best_hit_overhang", "best_hit_score_edge", "subject_besthit", "use_sw_tback", "query_loc",
               "parse_deflines"]
FLAGS = ("ungapped", "lcase_masking", "subject_besthit", "use_sw_tback", "parse_deflines")
ALL_MATRICES = [None, None, None, "BLOSUM45", "BLOSUM50", "BLOSUM80", "BLOSUM90", "PAM30", "PAM70", "PAM250"]


def short_query(r, subject, lo=7, hi=35):
    n = r.randint(lo, hi)
    if len(subject) <= n:
        return subject
    a = r.randrange(len(subject) - n)
    return mutate(r, subject[a:a + n], r.choice([0.0, 0.05, 0.1, 0.2]))


def defline(r, idx, style):
    """FASTA deflines in the forms BLAST+ reads: plain / with description / NCBI seq-id forms"""
    words = ["kinase", "protein", "putative", "hypothetical", "transporter", "binding", "domain", "receptor", "chain", "factor"]
    desc = " ".join(r.sample(words, r.randint(1, 3)))
    n = r.randint(10000, 99999)
    if style == "plain":
        return "s%d" % idx
    if style == "desc":
        return "s%d %s" % (idx, desc)
    if style == "sp":
        return "sp|P%05d|NAME%d_HUMAN %s" % (n, idx, desc)
    if style == "tr":
        return "tr|A0A%03d|A0A%03d_9XYZ %s OS=Homo sapiens" % (idx, idx, desc)
    if style == "gi_ref":
        return "gi|%d|ref|NP_%06d.%d| %s" % (n, n, r.randint(1, 3), desc)
    if style == "ref":
        return "ref|NP_%06d.%d| %s" % (n, r.randint(1, 3), desc)
    if style == "lcl":
        return "lcl|loc%d %s" % (idx, desc)
    if style == "gnl":
        return "gnl|dbx|id%d %s" % (idx, desc)
    if style == "pdb":
        return "pdb|%d%s%s|%s %s" % (r.randint(1, 9), r.choice("ABCDEFGH"), r.choice("ABCDEFGH") + r.choice("0123456789"), r.choice("ABC"), desc)
    if style == "gb":
        return "gb|AAA%05d.%d| %s" % (n, r.randint(1, 2), desc)
    if style == "emb":
        return "emb|CAA%05d.1| %s" % (n, desc)
    if style == "dbj":
        return "dbj|BAA%05d.1| %s" % (n, desc)
    if style == "pipe":
        return "id%d|extra %s" % (idx, desc)
    if style == "spaces":
        return "s%d  %s  " % (idx, desc)
    return "s%d" % idx


DEFLINE_STYLES = ["plain", "desc", "desc", "sp", "tr", "gi_ref", "ref", "lcl", "gnl", "pdb", "gb", "emb", "dbj", "pipe", "spaces"]


# the option sets and identifiers the group `refusals` probes (the program answers or refuses each; the engine must do the same)
REFUSAL_OPTIONS = [
    {"qcov_hsp_perc": -1}, {"qcov_hsp_perc": 101}, {"qcov_hsp_perc": 100.5}, {"qcov_hsp_perc": 100}, {"qcov_hsp_perc": 0},
    {"culling_limit": -1}, {"culling_limit": 0}, {"culling_limit": 1},
    {"best_hit_overhang": 0}, {"best_hit_overhang": 0.5}, {"best_hit_overhang": 0.6}, {"best_hit_overhang": -0.1}, {"best_hit_overhang": 0.49},
    {"best_hit_score_edge": 0}, {"best_hit_score_edge": 0.5}, {"best_hit_score_edge": 0.7}, {"best_hit_score_edge": 0.01},
    {"culling_limit": 2, "best_hit_overhang": 0.1}, {"culling_limit": 0, "best_hit_score_edge": 0.1}, {"culling_limit": 3, "best_hit_overhang": 0.1, "best_hit_score_edge": 0.1},
    {"query_loc": "0-10"}, {"query_loc": "10-5"}, {"query_loc": "abc"}, {"query_loc": "10"}, {"query_loc": "10-"}, {"query_loc": "-10"}, {"query_loc": "20,30"}, {"query_loc": "1-1"},
    {"query_loc": "5-5"}, {"query_loc": "1000000-2000000"}, {"query_loc": "10-20-30"}, {"query_loc": "1-2"}, {"query_loc": "3-10000"}, {"query_loc": " 5-30"}, {"query_loc": "05-030"},
    {"task": "foo"}, {"task": "blastn"}, {"task": "megablast"}, {"task": "blastp-short", "word_size": 8}, {"task": "blastp-fast", "word_size": 8}, {"task": "blastp-fast", "word_size": 1},
    {"task": "blastp-short", "matrix": "BLOSUM62"}, {"task": "blastp-fast", "matrix": "PAM30"}, {"task": "blastp", "matrix": "BLOSUM45"}, {"task": "blastp-short", "gapopen": 11, "gapextend": 1},
    {"matrix": "PAM30", "gapopen": 11, "gapextend": 1}, {"matrix": "BLOSUM45", "gapopen": 5, "gapextend": 3}, {"matrix": "BLOSUM62", "gapopen": 9}, {"matrix": "BLOSUM62", "gapextend": 2},
    {"matrix": "PAM250"}, {"matrix": "BLOSUM90"}, {"matrix": "BLOSUM50"}, {"matrix": "PAM70"}, {"matrix": "BLOSUM80"}, {"matrix": "BLOSUM45"},
    {"use_sw_tback": True, "ungapped": True, "comp_based_stats": 0}, {"use_sw_tback": True, "ungapped": True, "comp_based_stats": 2}, {"use_sw_tback": True, "comp_based_stats": 0},
    {"use_sw_tback": True, "comp_based_stats": 3}, {"use_sw_tback": True, "culling_limit": 2}, {"use_sw_tback": True, "best_hit_overhang": 0.1}, {"use_sw_tback": True, "subject_besthit": True},
    {"max_hsps": 0}, {"max_hsps": -1}, {"max_hsps": 1}, {"max_target_seqs": 0}, {"max_target_seqs": -1}, {"max_target_seqs": 1},
    {"subject_besthit": True, "ungapped": True, "comp_based_stats": 0}, {"qcov_hsp_perc": 50, "ungapped": True, "comp_based_stats": 0}, {"culling_limit": 2, "ungapped": True, "comp_based_stats": 0},
    {"evalue": 0}, {"evalue": -1}, {"word_size": 0}, {"word_size": 2}, {"word_size": 7}, {"threshold": 0}, {"threshold": -5}, {"window_size": -1},
    {"gapopen": -1, "gapextend": 1}, {"gapopen": 0, "gapextend": 0}, {"xdrop_gap": 0}, {"comp_based_stats": 4}, {"comp_based_stats": 5},
]
REFUSAL_DEFLINES = [None, "|", "||", "lcl|a|b", "a|b|c", "gi|abc", "gi|12", "pdb|1AB|C", "pdb|1ABC|", "pdb|1ABC|CC", "bbs|1", "gim|5", "pat|US|123|4", "sp|P12345", "sp|P12345|", "ref|NP_000001.1|",
                    "lcl|x", "gnl|db", "gnl||x", "x|", "|x", "12", "P12345", "1ABC_A", "gi|12|ref", "emb|CAA12345.1|", "tpg|BK000001.1|", "XP_123456", "a", "id with spaces", "ab|cd", "abc|d|e|f"]


def make_refusal(r, i):
    """one probe: the options of REFUSAL_OPTIONS[i % n] on a small related pair; after the option probes, identifiers of the subject (-subject, -parse_deflines) and of the query"""
    n = len(REFUSAL_OPTIONS)
    o = {"comp_based_stats": 2, "evalue": None}
    kind, mode = "related", "db"
    q, subs = make_pair(r, "related")
    q = q[:r.randint(30, 120)] if r.random() < 0.3 else q
    deflines = [None]
    if i < n * 3:
        probe = dict(REFUSAL_OPTIONS[i % n])
        if i // n == 1 and "query_loc" not in probe:
            mode = "subject"
        if i // n == 2 and r.random() < 0.5:
            probe["evalue"] = 1000
        o.update(probe)
        if o.get("query_loc") is not None:
            pass
    else:
        k = i - n * 3
        dl = REFUSAL_DEFLINES[k % len(REFUSAL_DEFLINES)]
        mode = "subject" if (k // len(REFUSAL_DEFLINES)) % 2 == 0 else "db"
        o["parse_deflines"] = True if (k // (2 * len(REFUSAL_DEFLINES))) % 2 == 0 else None
        deflines = [dl]
    subjects = [(subs[0]) if deflines[0] is None else subs[0]]
    sd = [defline(r, 1, "plain")]
    qd = ["q1"]
    if deflines[0] is not None:
        if (i // 2) % 2 == 0:
            sd = [deflines[0]]
        else:
            qd = [deflines[0]]
    return kind, o, list(zip(qd, [q])), list(zip(sd, subjects + list(extra_subjects(r, 1)))), mode


def make_run(r, group, piece_opts):
    """returns (kind, options, queries [(defline, seq)], subjects [(defline, seq)], mode)"""
    if group == "refusals":
        return make_refusal(r, piece_opts)
    o = {"comp_based_stats": r.choice([0, 1, 2, 3]), "evalue": None}
    kinds = ["related", "related", "biasq", "biass", "biasboth", "lowc", "twodomain", "unrelated", "repeat"]
    kind = r.choice(kinds)
    extra = 0 if r.random() < 0.7 else r.randint(1, 3)
    mode = "db"
    nq = 1
    style = "plain"
    short = False
    if r.random() < 0.55:
        o["gapopen"], o["gapextend"] = r.choice(BLOSUM62_GAPS)
    if group == "task_short":
        o["task"] = "blastp-short"
        kind = r.choice(["related", "related", "biasq", "twodomain", "unrelated", "repeat", "lowc"])
        short = r.random() < 0.8
        if r.random() < 0.5:
            o["comp_based_stats"] = None  # the program's default
        if r.random() < 0.45:
            o["gapopen"] = o["gapextend"] = None
        elif r.random() < 0.5:
            o["matrix"] = r.choice(["PAM30", "PAM30", "PAM70", "BLOSUM62", "BLOSUM80", "BLOSUM90", "BLOSUM45", "PAM250", "BLOSUM50"])
            o["gapopen"], o["gapextend"] = r.choice(MATRIX_GAPS.get(o["matrix"], BLOSUM62_GAPS))
        else:
            o["matrix"] = None
            o["gapopen"], o["gapextend"] = r.choice([(9, 1), (9, 1), (10, 1), (8, 1), (15, 3), (7, 2), (14, 2), (11, 1), (13, 3)])
        if r.random() < 0.3:
            o["word_size"] = r.choice([2, 3, 4, 5])
        if r.random() < 0.25:
            o["threshold"] = r.choice([8, 11, 14, 16, 18, 20])
        if r.random() < 0.3:
            o["evalue"] = r.choice([1e-3, 1, 10, 100, 1000, 20000])
        if r.random() < 0.15:
            o["seg"] = "yes"
    elif group == "task_fast":
        o["task"] = "blastp-fast"
        if r.random() < 0.5:
            o["comp_based_stats"] = None
        if r.random() < 0.3:
            o["word_size"] = r.choice([3, 4, 5, 6, 7])
        if r.random() < 0.25:
            o["threshold"] = r.choice([11, 13, 16, 18, 21, 24, 26])
        if r.random() < 0.3:
            o["evalue"] = r.choice([1e-3, 1, 10, 100, 1000])
        if r.random() < 0.2:
            o["matrix"] = r.choice(["BLOSUM45", "BLOSUM50", "BLOSUM80", "BLOSUM90", "PAM70", "PAM250", "PAM30"])
            o["gapopen"], o["gapextend"] = r.choice(MATRIX_GAPS[o["matrix"]])
        if r.random() < 0.2:
            o["window_size"] = r.choice([0, 20, 40, 60])
        if r.random() < 0.15:
            o["seg"] = "yes"
    elif group == "qcov_hsp_perc":
        o["qcov_hsp_perc"] = r.choice([0, 1, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 95, 98, 99, 99.5, 100, 12.5, 33.3, 66.7, 0.5])
        kind = r.choice(["related", "twodomain", "repeat", "biasq", "lowc", "related"])
        if r.random() < 0.3:
            o["max_hsps"] = r.choice([1, 2, 3])
        if r.random() < 0.3:
            o["evalue"] = r.choice([1, 10, 100, 1000])
        extra = 0 if r.random() < 0.4 else r.randint(1, 4)
        if r.random() < 0.25:
            o["max_target_seqs"] = r.choice([1, 2, 3])
            extra = r.randint(3, 8)
    elif group == "culling_limit":
        o["culling_limit"] = r.choice([0, 1, 1, 2, 2, 3, 4, 5, 8, 10, 20])
        kind = r.choice(["repeat", "twodomain", "related", "repeat", "lowc", "biasq"])
        o["evalue"] = r.choice([None, None, 10, 100, 1000, 20000])
        extra = r.choice([0, 1, 2, 3, 4, 6])
        if r.random() < 0.2:
            o["max_target_seqs"] = r.choice([1, 2, 3, 5])
        if r.random() < 0.2:
            o["max_hsps"] = r.choice([1, 2, 3])
    elif group == "best_hit":
        mode_ = r.random()
        if mode_ < 0.45:
            o["best_hit_overhang"] = r.choice([0.01, 0.05, 0.1, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.49])
            o["best_hit_score_edge"] = r.choice([0.01, 0.05, 0.1, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.49])
        elif mode_ < 0.65:
            o["best_hit_overhang"] = r.choice([0.01, 0.05, 0.1, 0.2, 0.3, 0.45])
        else:
            o["best_hit_score_edge"] = r.choice([0.01, 0.05, 0.1, 0.2, 0.3, 0.45])
        kind = r.choice(["repeat", "twodomain", "related", "repeat", "lowc", "biasq"])
        o["evalue"] = r.choice([None, None, 10, 100, 1000, 20000])
        extra = r.choice([0, 1, 2, 3, 4, 6])
        if r.random() < 0.2:
            o["max_target_seqs"] = r.choice([1, 2, 3, 5])
    elif group == "subject_besthit":
        o["subject_besthit"] = True
        kind = r.choice(["repeat", "twodomain", "related", "repeat", "lowc", "biasq"])
        o["evalue"] = r.choice([None, None, 10, 100, 1000, 20000])
        extra = r.choice([0, 1, 2, 3])
        if r.random() < 0.2:
            o["max_hsps"] = r.choice([1, 2, 3])
        if r.random() < 0.2:
            o["qcov_hsp_perc"] = r.choice([10, 30, 50])
    elif group == "use_sw_tback":
        o["use_sw_tback"] = True
        kind = r.choice(["related", "related", "biasq", "biass", "biasboth", "lowc", "twodomain", "unrelated", "repeat"])
        # the Smith-Waterman traceback repeats a full dynamic program for every further alignment below the cut-off: a large E-value lets a run take minutes
        o["evalue"] = r.choice([None, None, 10, 1, 1e-3, 10, 30])
        if r.random() < 0.3:
            o["matrix"] = r.choice(["BLOSUM45", "BLOSUM50", "BLOSUM80", "BLOSUM90", "PAM30", "PAM70", "PAM250"])
            o["gapopen"], o["gapextend"] = r.choice(MATRIX_GAPS[o["matrix"]])
        if r.random() < 0.15:
            o["seg"] = "yes"
        if r.random() < 0.15:
            o["max_hsps"] = r.choice([1, 2, 3])
        if r.random() < 0.3:
            mode = "subject"
        if r.random() < 0.15:
            nq = r.randint(2, 3)
        if r.random() < 0.1:
            o["max_target_seqs"] = r.choice([1, 2, 3])
            extra = r.randint(3, 8)
        if r.random() < 0.08:
            o["dbsize"] = r.choice([1000, 100000, 100000000])
        if r.random() < 0.08:
            o["searchsp"] = r.choice([5000, 12345678, 100000000000])
        if r.random() < 0.06:
            o["word_size"] = r.choice([2, 4, 5])
        if r.random() < 0.05:
            o["ungapped"] = True  # -use_sw_tback needs a gapped search: the program refuses
            o["comp_based_stats"] = 0
            o["gapopen"] = o["gapextend"] = None
    elif group == "query_loc":
        kind = r.choice(["related", "twodomain", "repeat", "biasq", "lowc", "related"])
        o["query_loc"] = "LOC"  # resolved against the query length below
        o["evalue"] = r.choice([None, None, 10, 100, 1000])
        if r.random() < 0.2:
            o["seg"] = "yes"
        if r.random() < 0.15:
            o["max_hsps"] = r.choice([1, 2])
    elif group == "subject_fasta":
        mode = "subject"
        kind = r.choice(kinds)
        extra = r.choice([0, 1, 2, 3, 4, 6])
        o["evalue"] = r.choice([None, None, 10, 1, 1e-3, 100])
        if r.random() < 0.3:
            o["matrix"] = r.choice(["BLOSUM45", "BLOSUM50", "BLOSUM80", "BLOSUM90", "PAM30", "PAM70", "PAM250"])
            o["gapopen"], o["gapextend"] = r.choice(MATRIX_GAPS[o["matrix"]])
        if r.random() < 0.2:
            o["max_hsps"] = r.choice([1, 2, 3])
        if r.random() < 0.15:
            o["seg"] = "yes"
        if r.random() < 0.15:
            o["ungapped"] = True
            o["comp_based_stats"] = 0
            o["gapopen"] = o["gapextend"] = None
        if r.random() < 0.1:
            o["dbsize"] = r.choice([1000, 100000, 100000000])
        if r.random() < 0.1:
            o["searchsp"] = r.choice([5000, 12345678, 100000000000])
        if r.random() < 0.15:
            o["max_target_seqs"] = r.choice([1, 2, 3])
    elif group == "multi_query":
        nq = r.randint(2, 5)
        mode = "db" if r.random() < 0.7 else "subject"
        extra = r.choice([0, 1, 2, 3, 4])
        o["evalue"] = r.choice([None, None, 10, 1, 100])
        if r.random() < 0.2:
            o["seg"] = "yes"
        if r.random() < 0.2:
            o["max_target_seqs"] = r.choice([1, 2, 3])
        if r.random() < 0.15:
            o["max_hsps"] = r.choice([1, 2])
        if r.random() < 0.15:
            o["qcov_hsp_perc"] = r.choice([20, 50, 80])
        if r.random() < 0.15:
            o["subject_besthit"] = True
    elif group == "parse_deflines":
        o["parse_deflines"] = True if r.random() < 0.8 else None
        mode = r.choice(["subject", "subject", "db"])
        nq = r.choice([1, 1, 2, 3])
        extra = r.choice([0, 1, 2, 3])
        style = "mixed"
        o["comp_based_stats"] = r.choice([0, 2])
    elif group == "many_subjects":
        o["max_target_seqs"] = r.choice([1, 2, 3, 4, 5])
        extra = r.randint(10, 22)
        kind = r.choice(["related", "twodomain", "repeat"])
        o["comp_based_stats"] = r.choice([0, 0, 0, 1, 2])
        o["evalue"] = r.choice([10, 100, 1000])
        if r.random() < 0.4:
            o["qcov_hsp_perc"] = r.choice([20, 40, 60])
        if r.random() < 0.2:
            o["culling_limit"] = r.choice([1, 2, 3])
        if r.random() < 0.2:
            o["best_hit_overhang"] = r.choice([0.1, 0.2])
    elif group == "combos":
        picks = r.sample(["task_short", "task_fast", "qcov", "culling", "besthit", "sbh", "sw", "loc", "subject", "multi", "parse", "maxt", "matrix", "seg", "ungapped"], r.randint(2, 4))
        if "task_short" in picks:
            o["task"] = "blastp-short"; short = True
        elif "task_fast" in picks:
            o["task"] = "blastp-fast"
        if "qcov" in picks:
            o["qcov_hsp_perc"] = r.choice([10, 30, 50, 80])
        if "culling" in picks:
            o["culling_limit"] = r.choice([1, 2, 3, 5])
        elif "besthit" in picks:
            o["best_hit_overhang"] = r.choice([0.05, 0.1, 0.2])
            o["best_hit_score_edge"] = r.choice([0.05, 0.1, 0.2])
        if "sbh" in picks:
            o["subject_besthit"] = True
        if "sw" in picks:
            o["use_sw_tback"] = True
        if "loc" in picks:
            o["query_loc"] = "LOC"
        if "subject" in picks:
            mode = "subject"
        if "multi" in picks:
            nq = r.randint(2, 3)
        if "parse" in picks:
            o["parse_deflines"] = True
            style = "mixed"
        if "maxt" in picks:
            o["max_target_seqs"] = r.choice([1, 2, 3]); extra = max(extra, r.randint(3, 8))
        if "matrix" in picks:
            o["matrix"] = r.choice(["BLOSUM45", "BLOSUM50", "BLOSUM80", "BLOSUM90", "PAM30", "PAM70", "PAM250"])
            o["gapopen"], o["gapextend"] = r.choice(MATRIX_GAPS[o["matrix"]])
        if "seg" in picks:
            o["seg"] = "yes"
        if "ungapped" in picks and "sw" not in picks:
            o["ungapped"] = True; o["comp_based_stats"] = 0; o["gapopen"] = o["gapextend"] = None
        kind = r.choice(["related", "twodomain", "repeat", "lowc", "biasq"])
        o["evalue"] = r.choice([None, 10, 100, 1000])
        if o.get("use_sw_tback") and o["evalue"] in (100, 1000):
            o["evalue"] = 30
    # a pair per query
    queries = []
    subjects = []
    for k in range(nq):
        q, subs = make_pair(r, kind if k == 0 else r.choice(kinds))
        if short and k == 0:
            q = short_query(r, subs[0])
        queries.append(q)
        if k == 0 or group in ("multi_query", "combos", "parse_deflines"):
            subjects += subs
    subjects += extra_subjects(r, extra)
    if group == "multi_query" and r.random() < 0.3:
        subjects += [queries[0][r.randint(0, 5):r.randint(40, 80)]]  # a subject that is a piece of a query
    # deflines
    qd, sd = [], []
    for k in range(len(queries)):
        # query identifiers never equal a subject identifier (the program prints a subject that shares its identifier with a query from the query's sequence)
        qd.append(defline(r, 90 + k + 1, "plain" if style != "mixed" else r.choice(DEFLINE_STYLES)).replace("s%d" % (90 + k + 1), "q%d" % (k + 1)))
    for k in range(len(subjects)):
        sd.append(defline(r, k + 1, "plain" if (style != "mixed" or mode == "db") else r.choice(DEFLINE_STYLES)))
    if mode == "db" and style == "mixed":
        sd = [defline(r, k + 1, "plain" if r.random() < 0.5 else r.choice(DEFLINE_STYLES)) for k in range(len(subjects))]
    if o.get("query_loc") == "LOC":
        n = len(queries[0])
        a = r.randint(1, max(1, n // 2))
        b = r.randint(min(n, a + 8), n)
        o["query_loc"] = "%d-%d" % (a, b)
    return kind, o, list(zip(qd, queries)), list(zip(sd, subjects)), mode


def option_args(o):
    args = []
    for k in OPTION_KEYS:
        v = o.get(k)
        if v is None:
            continue
        if k in FLAGS:
            if v:
                args.append("-" + k)
            continue
        args += ["-" + k, str(v)]
    return args


def run_blastp(d, queries, subjects, o, mode):
    with open(os.path.join(d, "q.fa"), "w") as f:
        for dl, s in queries:
            f.write(">%s\n%s\n" % (dl, s))
    with open(os.path.join(d, "db.fa"), "w") as f:
        for dl, s in subjects:
            f.write(">%s\n%s\n" % (dl, s))
    cmd = ["blastp", "-query", os.path.join(d, "q.fa"), "-outfmt", "5", "-num_threads", "1"]
    if mode == "subject":
        cmd += ["-subject", os.path.join(d, "db.fa")]
    else:
        mk = subprocess.run(["makeblastdb", "-in", os.path.join(d, "db.fa"), "-dbtype", "prot", "-out", os.path.join(d, "db")], capture_output=True, text=True)
        if mk.returncode != 0:
            return None, "makeblastdb: " + mk.stderr.strip().replace("\n", " ").replace(d, "<dir>")
        cmd += ["-db", os.path.join(d, "db")]
    cmd += option_args(o)
    out = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
    return out, " ".join(cmd[1:])


def parse(out, d):
    if out.returncode != 0:
        text = out.stderr.strip().replace("\n", " ").replace("\t", " ").replace(d, "<dir>")
        return "refused", text or "exit code %d without a message" % out.returncode, [], [], {}
    root = ET.fromstring(out.stdout)
    rows, iters = [], []
    stats = {}
    for qi, it in enumerate(root.iter("Iteration")):
        iters.append([it.findtext("Iteration_query-ID"), it.findtext("Iteration_query-def"), it.findtext("Iteration_query-len")])
        for hit in it.iter("Hit"):
            hid, hdef, hacc = hit.findtext("Hit_id") or "", hit.findtext("Hit_def") or "", hit.findtext("Hit_accession") or ""
            for h in hit.iter("Hsp"):
                rows.append([str(qi), hid, hdef, hacc, h.findtext("Hsp_query-from"), h.findtext("Hsp_query-to"), h.findtext("Hsp_hit-from"), h.findtext("Hsp_hit-to"), h.findtext("Hsp_score"),
                             h.findtext("Hsp_bit-score"), h.findtext("Hsp_evalue"), h.findtext("Hsp_identity"), h.findtext("Hsp_positive"), h.findtext("Hsp_align-len")])
        if qi == 0:
            s = it.find(".//Statistics")
            if s is not None:
                for tag in ("db-num", "db-len", "hsp-len", "eff-space", "kappa", "lambda", "entropy"):
                    stats[tag] = s.findtext("Statistics_" + tag) or ""
    return "ok", "", rows, iters, stats


def format_options(o):
    return ";".join("%s=%s" % (k, ("1" if o[k] is True else o[k])) for k in OPTION_KEYS if o.get(k) is not None)


def run_case(idx, group, kind, o, queries, subjects, mode):
    with tempfile.TemporaryDirectory() as d1:
        out1, cmd = run_blastp(d1, queries, subjects, o, mode)
        if out1 is None:
            out2, cmd2 = run_blastp(d1, queries, subjects, o, mode)
            return idx, group, kind, o, queries, subjects, mode, "dbrefused", cmd, [], [], {}, out2 is None and cmd2 == cmd
        out2, _ = run_blastp(d1, queries, subjects, o, mode)
        same = (out1.returncode == out2.returncode and out1.stdout == out2.stdout and out1.stderr == out2.stderr)
        status, msg, rows, iters, st = parse(out1, d1)
        return idx, group, kind, o, queries, subjects, mode, status, msg, rows, iters, st, same


def main():
    args = sys.argv[1:]
    if len(args) < 1:
        raise SystemExit(__doc__)
    out = args[0]
    if os.path.isabs(out) or ".." in out.replace("\\", "/").split("/") or out.startswith("~"):
        raise SystemExit("refused: the output path must be relative to the work directory (no absolute path, no .., no ~)")
    per_group = int(args[1]) if len(args) > 1 else 320
    seed = int(args[2]) if len(args) > 2 else 20261222
    groups = args[3].split(",") if len(args) > 3 else GROUPS
    cases = []
    for g in groups:
        r = random.Random("%d-%s" % (seed, g))
        for i in range(per_group):
            kind, o, q, s, mode = make_run(r, g, i)
            cases.append((g, kind, o, q, s, mode))
    results = []
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(run_case, i, g, kind, o, q, s, mode) for i, (g, kind, o, q, s, mode) in enumerate(cases)]
        for f in futs:
            results.append(f.result())
    hsp_lines = ["case\tquery\thit_id\thit_def\thit_accession\tqstart\tqend\tsstart\tsend\tscore\tbits\tevalue\tidentities\tpositives\tlength"]
    case_lines = ["case\tgroup\tkind\toptions\tmode\tstatus\tmessage\tdeterministic\tdb_num\tdb_len\thsp_len\teff_space\tkappa\tlambda\tentropy\tqueries\tsubjects\titerations"]
    nondet = refused = dbrefused = 0
    for idx, group, kind, o, queries, subjects, mode, status, msg, rows, iters, st, same in results:
        if same == "0" or same is False:
            nondet += 1
        if status == "refused":
            refused += 1
        if status == "dbrefused":
            dbrefused += 1
        case_lines.append("\t".join([str(idx), group, kind, format_options(o), mode, status, msg if status != "ok" else "", same if isinstance(same, str) else ("1" if same else "0")]
                                    + [st.get(t, "") for t in ("db-num", "db-len", "hsp-len", "eff-space", "kappa", "lambda", "entropy")]
                                    + [json.dumps(queries, separators=(",", ":")), json.dumps(subjects, separators=(",", ":")), json.dumps(iters, separators=(",", ":"))]))
        for row in rows:
            hsp_lines.append("\t".join([str(idx)] + row))
    d_ = os.path.dirname(out)
    stem, _, rest = os.path.basename(out).partition(".")
    cases_path = os.path.join(d_, stem + "_cases." + rest) if rest else os.path.join(d_, stem + "_cases")
    for path, lines in ((out, hsp_lines), (cases_path, case_lines)):
        with open(path, "wb") as raw:
            with gzip.GzipFile(filename="", mode="wb", fileobj=raw, compresslevel=9, mtime=0) as gz:
                gz.write(("\n".join(lines) + "\n").encode())
    print("cases", len(cases), "hsp rows", len(hsp_lines) - 1, "nondeterministic", nondet, "refused by the program", refused, "database refused by makeblastdb", dbrefused, "->", out, cases_path)


if __name__ == "__main__":
    main()
